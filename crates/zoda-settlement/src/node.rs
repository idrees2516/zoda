//! The node settlement loop — DA posting wired into the batch cadence with
//! L1 anchor amortization.
//!
//! This is the driver an ethrex/perp-options-clob node runs alongside
//! block production: every settlement window it consumes one batch
//! payload, RS-encodes it (BLAKE3 commitments), fans the **parallel
//! committee round** out (seal → open → attest, one custodian per core),
//! checks the quorum, and records the batch in the [`AnchorLedger`] —
//! which posts one long-term-signed L1 anchor per `cadence` batches
//! (root amortization; WOTS+C 288 B auth by default, SLH-DSA-128s
//! available).
//!
//! ```text
//! payload ─► encode ─► distribute ∥ ─► custodians open+attest ∥ ─► quorum ─► anchor ledger
//!            (AVX-512      (ML-KEM×n,     (ML-DSA-65×n,            (k-of-n     (1 per cadence:
//!             RS kernels)   ~4 ms/16      ~4 ms/16 cores)          threshold)  ~124 B/batch on L1
//!                           cores)
//! ```
//!
//! Two availability models run side by side: committee quorum (custodian
//! attestations) and, when `tensor_sampling` is configured, the
//! light-client tensor-code DAS session ([`crate::sampling`]) — so a
//! verifier may choose sampling over committee trust where desired.

use crate::anchor::{AnchorLedger, AnchorScheme, DEFAULT_ANCHOR_CADENCE, L1Anchor};
use crate::parallel::{
    collect_certificates_parallel, distribute_parallel, open_all_parallel,
};
use crate::pipeline::{
    Custodian, Distribution, SettlementBatch, ShardedBatch, verify_availability,
};
use crate::rs::RsConfig;
use crate::sampling::{tensor_encode_chunks, TensorGrid};
use std::time::{Duration, Instant};
use zoda_das::session::{DasSessionReport, SessionConfig, Verdict};
use zoda_math::ZodaRng;
use zoda_wots::Account;

/// Configuration of the settlement loop.
#[derive(Clone, Debug)]
pub struct SettlementLoopConfig {
    /// RS shape for every batch.
    pub rs: RsConfig,
    /// Custodian committee size (≥ `n` recommended; shard i → custodian
    /// i mod committee_size).
    pub committee: usize,
    /// Distinct custodian attestations required for availability.
    pub threshold: usize,
    /// Batches amortized under one L1 anchor.
    pub anchor_cadence: usize,
    /// Long-term anchor signature scheme (WOTS+C by default — the swap-in
    /// successor to SLH-DSA-128s; see [`crate::anchor`]).
    pub anchor_scheme: AnchorScheme,
    /// Worker threads for the committee round (0 = one per core).
    pub threads: usize,
    /// Tensor-code DAS sampling shape for light-client verification
    /// (`None` disables the sampling path).
    pub sampling: Option<TensorSamplingConfig>,
}

impl Default for SettlementLoopConfig {
    fn default() -> Self {
        SettlementLoopConfig {
            rs: RsConfig::new(16, 32),
            committee: 32,
            threshold: 22, // > 2/3 of 32 — Byzantine-safe quorum
            anchor_cadence: DEFAULT_ANCHOR_CADENCE,
            anchor_scheme: AnchorScheme::WotsC,
            threads: 0,
            sampling: None,
        }
    }
}

/// A 32-byte anchor-account seed from OS entropy (evaluation shape —
/// production provisions the WOTS+C anchor account from an HSM and
/// passes it via [`AnchorLedger::with_wots`]).
fn os_anchor_seed() -> [u8; 32] {
    use std::collections::hash_map::RandomState;
    use std::hash::{BuildHasher, Hasher};
    let mut out = [0u8; 32];
    for chunk in out.chunks_exact_mut(8) {
        let seed = RandomState::new().build_hasher().finish();
        chunk.copy_from_slice(&seed.to_le_bytes());
    }
    out
}

/// Light-client sampling parameters for the loop.
#[derive(Clone, Debug)]
pub struct TensorSamplingConfig {
    /// Data-grid rows (power of two).
    pub m: usize,
    /// Data-grid columns (power of two).
    pub k: usize,
    /// Target rectangle-escape probability (default 2^-40).
    pub target_miss: f64,
    /// Lines drawn per round.
    pub batch: usize,
    /// Maximum total lines.
    pub max_samples: usize,
}

impl TensorSamplingConfig {
    /// Production default: 64×64 grids at 2^-40 escape target.
    pub fn production() -> Self {
        TensorSamplingConfig {
            m: 64,
            k: 64,
            target_miss: 2f64.powi(-40),
            batch: 16,
            max_samples: 512,
        }
    }

    fn session_config(&self) -> SessionConfig {
        SessionConfig {
            target_miss: self.target_miss,
            batch: self.batch,
            max_samples: self.max_samples,
            custody_columns: Vec::new(),
        }
    }
}

/// Per-phase timings of one settled batch (microseconds).
#[derive(Clone, Copy, Debug, Default)]
pub struct LoopTimings {
    pub encode_us: u64,
    pub seal_us: u64,
    pub open_us: u64,
    pub attest_us: u64,
    pub quorum_us: u64,
    pub anchor_us: u64,
    pub sampling_us: u64,
}

impl LoopTimings {
    /// Total excluding sampling (the DA posting path proper).
    pub fn posting_us(&self) -> u64 {
        self.encode_us + self.seal_us + self.open_us + self.attest_us + self.quorum_us
            + self.anchor_us
    }
}

/// The DAS sampling verdict summary attached to a settled batch.
#[derive(Clone, Copy, Debug)]
pub struct SamplingSummary {
    pub rounds: usize,
    pub rows_drawn: usize,
    pub cols_drawn: usize,
    /// Exact rectangle-escape probability achieved by the union of draws.
    pub miss_probability: f64,
    pub verdict: Verdict,
    pub grids: usize,
}

impl SamplingSummary {
    pub fn available(&self) -> bool {
        self.verdict == Verdict::Available
    }
    pub fn confidence(&self) -> f64 {
        1.0 - self.miss_probability
    }
}

/// Outcome of one batch through the settlement loop.
#[derive(Clone, Debug)]
pub struct LoopOutcome {
    pub batch_id: [u8; 32],
    pub merkle_root: [u8; 32],
    /// Distinct custodians in the verified quorum.
    pub quorum_signers: usize,
    pub timings: LoopTimings,
    /// Emitted when the anchor window filled (root amortization event).
    pub anchor: Option<L1Anchor>,
    /// Light-client tensor-code sampling summary (when configured).
    pub sampling: Option<SamplingSummary>,
    /// Total elapsed for the whole `settle` call.
    pub total: Duration,
}

/// The settlement loop state: committee + anchor ledger.
pub struct SettlementLoop {
    config: SettlementLoopConfig,
    custodians: Vec<Custodian>,
    ledger: AnchorLedger,
}

impl SettlementLoop {
    /// Build the loop with a freshly generated committee and ledger.
    pub fn new(config: SettlementLoopConfig) -> SettlementLoop {
        let committee = config.committee.max(config.rs.n);
        let custodians: Vec<Custodian> = (0..committee).map(|_| Custodian::generate()).collect();
        let ledger = match config.anchor_scheme {
            AnchorScheme::SlhDsa => AnchorLedger::new(config.anchor_cadence.max(1)),
            AnchorScheme::WotsC => {
                AnchorLedger::with_wots(config.anchor_cadence.max(1), Account::from_master_seed(os_anchor_seed()))
            }
        };
        SettlementLoop {
            config,
            custodians,
            ledger,
        }
    }

    /// The rolling amortized L1 footprint per batch so far.
    pub fn amortized_l1_bytes_per_batch(&self) -> f64 {
        self.ledger.amortized_l1_bytes_per_batch()
    }

    /// Anchor chain tip (what the next anchor commits to).
    pub fn chain_tip(&self) -> [u8; 32] {
        self.ledger.chain_tip()
    }

    /// Number of batches settled so far.
    pub fn batches_settled(&self) -> u64 {
        self.ledger.batches_seen()
    }

    /// Settle one payload: the full DA posting round.
    pub fn settle_payload(&mut self, payload: Vec<u8>) -> LoopOutcome {
        let t_total = Instant::now();

        // 1. RS encode (AVX-512 kernels where dispatched).
        let t0 = Instant::now();
        let batch = SettlementBatch::new(payload.clone());
        let sharded = ShardedBatch::encode(&batch, self.config.rs);
        let encode_us = t0.elapsed().as_micros() as u64;

        // 2. Parallel committee round: seal → open → attest.
        let t0 = Instant::now();
        let dist: Distribution =
            distribute_parallel(&sharded, &self.custodians, self.config.threads)
                .expect("committee nonempty");
        let seal_us = t0.elapsed().as_micros() as u64;

        let t0 = Instant::now();
        let opened = open_all_parallel(&sharded, &self.custodians, &dist, self.config.threads);
        let open_us = t0.elapsed().as_micros() as u64;

        let t0 = Instant::now();
        let certificates = collect_certificates_parallel(
            &sharded,
            &self.custodians,
            &opened,
            self.config.threads,
        );
        let attest_us = t0.elapsed().as_micros() as u64;

        // 3. Quorum.
        let t0 = Instant::now();
        let quorum_signers = match verify_availability(&certificates, self.config.threshold) {
            Ok(q) => q.signers,
            Err(_) => 0,
        };
        let quorum_us = t0.elapsed().as_micros() as u64;

        // 4. Anchor ledger (L1 cadence).
        let t0 = Instant::now();
        let anchor = self.ledger.push(&sharded);
        let anchor_us = t0.elapsed().as_micros() as u64;

        // 5. Optional light-client tensor DAS sampling.
        let mut sampling_us = 0u64;
        let mut sampling = None;
        if let Some(sc) = self.config.sampling.clone() {
            let t0 = Instant::now();
            let grids = tensor_encode_chunks(&payload, sc.m, sc.k);
            let session = sc.session_config();
            let mut rng = ZodaRng::from_seed(*b"zoda-settlement-loop-das-seed000");
            let reports: Vec<DasSessionReport> = grids
                .iter()
                .filter_map(|g: &TensorGrid| g.verify_by_sampling(&session, &mut rng))
                .collect();
            let miss = reports
                .iter()
                .map(|r| r.miss_probability)
                .fold(1.0, f64::min);
            let verdict = if reports.iter().all(|r| r.verdict == Verdict::Available) {
                Verdict::Available
            } else if reports.iter().any(|r| r.verdict == Verdict::Rejected) {
                Verdict::Rejected
            } else {
                Verdict::Insufficient
            };
            sampling = Some(SamplingSummary {
                rounds: reports.iter().map(|r| r.rounds).sum(),
                rows_drawn: reports.iter().map(|r| r.rows_drawn.len()).sum(),
                cols_drawn: reports.iter().map(|r| r.cols_drawn.len()).sum(),
                miss_probability: miss,
                verdict,
                grids: reports.len(),
            });
            sampling_us = t0.elapsed().as_micros() as u64;
        }

        LoopOutcome {
            batch_id: sharded.batch_id,
            merkle_root: sharded.merkle_root,
            quorum_signers,
            timings: LoopTimings {
                encode_us,
                seal_us,
                open_us,
                attest_us,
                quorum_us,
                anchor_us,
                sampling_us,
            },
            anchor,
            sampling,
            total: t_total.elapsed(),
        }
    }
}

/// Aggregate summary over many settled batches (the push-to-ceiling shape).
#[derive(Clone, Debug)]
pub struct LoopSummary {
    pub batches: usize,
    pub payload_bytes: usize,
    /// Batches whose quorum verified at (or above) threshold.
    pub quorum_ok: usize,
    pub anchors: usize,
    pub l1_bytes: u64,
    /// Mean per-phase timings in microseconds.
    pub mean_timings: LoopTimings,
    /// Wall-clock batches per second.
    pub batches_per_sec: f64,
    /// Wall-clock payload bytes per second through the whole loop.
    pub bytes_per_sec: f64,
    /// Amortized L1 bytes per batch (root amortization).
    pub amortized_l1_bytes_per_batch: f64,
    /// Worst-case per-batch posting latency (µs) — the p100 of the run.
    pub worst_posting_us: u64,
}

/// Drive `batches` payloads through a fresh [`SettlementLoop`].
pub fn run_settlement_loop(
    payloads: Vec<Vec<u8>>,
    config: SettlementLoopConfig,
) -> (LoopSummary, Vec<LoopOutcome>) {
    let total_payload_bytes: usize = payloads.iter().map(|p| p.len()).sum();
    let mut r#loop = SettlementLoop::new(config);
    let mut outcomes = Vec::with_capacity(payloads.len());
    let t0 = Instant::now();
    for payload in payloads {
        outcomes.push(r#loop.settle_payload(payload));
    }
    let wall = t0.elapsed();
    let n = outcomes.len();
    let mut quorum_ok = 0usize;
    let mut worst = 0u64;
    for o in &outcomes {
        if o.quorum_signers > 0 {
            quorum_ok += 1;
        }
        worst = worst.max(o.timings.posting_us());
    }
    let mean = |f: fn(&LoopTimings) -> u64| -> u64 {
        if n == 0 {
            0
        } else {
            outcomes.iter().map(|o| f(&o.timings)).sum::<u64>() / n as u64
        }
    };
    let summary = LoopSummary {
        batches: n,
        payload_bytes: total_payload_bytes,
        quorum_ok,
        anchors: outcomes.iter().filter(|o| o.anchor.is_some()).count(),
        l1_bytes: r#loop.ledger.l1_bytes_posted(),
        mean_timings: LoopTimings {
            encode_us: mean(|t| t.encode_us),
            seal_us: mean(|t| t.seal_us),
            open_us: mean(|t| t.open_us),
            attest_us: mean(|t| t.attest_us),
            quorum_us: mean(|t| t.quorum_us),
            anchor_us: mean(|t| t.anchor_us),
            sampling_us: mean(|t| t.sampling_us),
        },
        batches_per_sec: n as f64 / wall.as_secs_f64().max(1e-9),
        bytes_per_sec: total_payload_bytes as f64 / wall.as_secs_f64().max(1e-9),
        amortized_l1_bytes_per_batch: r#loop.amortized_l1_bytes_per_batch(),
        worst_posting_us: worst,
    };
    (summary, outcomes)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(len: usize) -> Vec<u8> {
        let mut x = 0x1234_5678_9ABC_DEF0u64;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push((x >> 32) as u8);
        }
        out
    }

    fn small_config() -> SettlementLoopConfig {
        SettlementLoopConfig {
            rs: RsConfig::new(4, 8),
            committee: 8,
            threshold: 6,
            anchor_cadence: 4,
            anchor_scheme: AnchorScheme::WotsC,
            threads: 2,
            sampling: None,
        }
    }

    #[test]
    fn loop_settles_batches_with_quorum() {
        let mut r#loop = SettlementLoop::new(small_config());
        let outcome = r#loop.settle_payload(payload(1024));
        assert!(outcome.quorum_signers >= 6, "quorum verified");
        assert_eq!(outcome.batch_id.len(), 32);
        assert!(outcome.timings.seal_us > 0);
        assert!(outcome.anchor.is_none(), "cadence 4 not yet reached");
    }

    #[test]
    fn anchor_cadence_emits_and_amortizes() {
        let mut cfg = small_config();
        cfg.anchor_cadence = 2;
        let mut r#loop = SettlementLoop::new(cfg);
        let o1 = r#loop.settle_payload(payload(256));
        assert!(o1.anchor.is_none());
        let o2 = r#loop.settle_payload(payload(256));
        let anchor = o2.anchor.expect("second batch emits anchor");
        assert!(anchor.verify(), "anchor self-verifies");
        assert_eq!(o2.merkle_root, anchor.batches[1].merkle_root);
        // amortization strictly below one raw blob
        assert!(r#loop.amortized_l1_bytes_per_batch() < 131_072.0);
    }

    #[test]
    fn loop_with_sampling_verifies_by_sampling() {
        let mut cfg = small_config();
        cfg.sampling = Some(TensorSamplingConfig {
            m: 8,
            k: 8,
            target_miss: 2f64.powi(-20),
            batch: 8,
            max_samples: 64,
        });
        let mut r#loop = SettlementLoop::new(cfg);
        let outcome = r#loop.settle_payload(payload(512));
        let sampling = outcome.sampling.expect("sampling configured");
        assert!(sampling.available(), "verdict {:?}", sampling.verdict);
        assert!(sampling.grids >= 1);
        assert!(sampling.confidence() >= 1.0 - 2f64.powi(-20));
    }

    #[test]
    fn multi_batch_summary_counts_anchors() {
        let payloads: Vec<Vec<u8>> = (0..8).map(|_| payload(512)).collect();
        let (summary, outcomes) = run_settlement_loop(payloads, {
            let mut c = small_config();
            c.anchor_cadence = 4;
            c
        });
        assert_eq!(summary.batches, 8);
        assert_eq!(summary.quorum_ok, 8);
        assert_eq!(summary.anchors, 2, "8 batches / cadence 4 = 2 anchors");
        assert_eq!(outcomes.len(), 8);
        assert!(summary.amortized_l1_bytes_per_batch > 0.0);
    }

    #[test]
    fn quorum_failure_is_reported_not_panicked() {
        let mut cfg = small_config();
        cfg.threshold = 100; // impossible quorum
        let mut r#loop = SettlementLoop::new(cfg);
        let outcome = r#loop.settle_payload(payload(256));
        assert_eq!(outcome.quorum_signers, 0, "quorum must fail closed");
    }
}
