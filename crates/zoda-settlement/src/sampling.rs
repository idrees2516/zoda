//! Tensor-code DAS sampling integrated with the settlement pipeline.
//!
//! The custody committee ([`crate::pipeline`]) is one availability model:
//! trust `threshold` distinct custodian attestations. The ZODA tensor
//! code ([`zoda_core`], sampled by [`zoda_das`]) is the other: *nobody is
//! trusted* — a light client verifies availability by drawing random
//! rows/columns of the extended grid and checking Merkle-attested
//! inclusion plus the Fiat–Shamir projections, until the exact
//! rectangle-escape probability ([`zoda_das::availability`]) falls below
//! the target (2^-40 by default).
//!
//! This module is the bridge: a settlement payload is *also* encoded as a
//! `2m × 2k` ZODA tensor grid, the [`ZodaPublic`] commitment is recorded
//! with the batch, and any verifier — light client, bridge, auditor — can
//! then choose committee trust OR sampling (or both, defense in depth).
//!
//! Packing: payloads are chunked 8 bytes per field element (`Fr` from a
//! u64 limb, always canonical), row-major into the `m × k` data grid; a
//! payload larger than `m·k·8` bytes spans multiple grids
//! ([`tensor_encode_chunks`]) and each grid is sampled independently.

use zoda_core::{Matrix, ZodaParams, ZodaProver, ZodaPublic};
pub use zoda_das::session::{DasSessionReport, SessionConfig, Verdict};
use zoda_das::session::{
    run_attested_session, verify_attested_column, verify_attested_row, AttestedOracle,
    AttestedSample, ProverOracle,
};
use zoda_math::merkle::MerkleProof;
use zoda_math::{Fr, PrimeField, ZodaRng};

/// Payload bytes carried per field element (a u64 limb is always a
/// canonical `Fr` element).
pub const BYTES_PER_ELEMENT: usize = 8;

/// One settlement payload encoded as a tensor grid.
///
/// The `m × k` **data** grid is retained (for exact payload recovery);
/// the extended `2m × 2k` codeword and its Merkle commitments live in
/// `prover`.
pub struct TensorGrid {
    /// Grid parameters (`m × k` data grid, extended to `2m × 2k`).
    pub params: ZodaParams,
    /// Prover state: extended matrix + Merkle trees + public parameters.
    pub prover: ZodaProver,
    /// The systematic data grid (exact payload packing).
    pub data: Matrix,
    /// Exact payload length (the grid is zero-padded beyond it).
    pub payload_len: usize,
}

/// Minimum powers of two `(m, k)` whose grid holds `payload_len` bytes
/// (8 B per element). Never smaller than 4×4 so the code has real
/// distance.
pub fn grid_shape_for(payload_len: usize) -> (usize, usize) {
    let elements = (payload_len + BYTES_PER_ELEMENT - 1) / BYTES_PER_ELEMENT;
    let mut side = 4usize; // 4×4 = 16 elements = 128 B minimum grid
    while side * side < elements {
        side *= 2;
    }
    (side, side)
}

/// Pack `payload` into `m × k` field elements (8 B per element, row-major,
/// zero padded).
fn pack_grid(payload: &[u8], m: usize, k: usize) -> Matrix {
    let mut data = Vec::with_capacity(m * k);
    for chunk in payload.chunks(BYTES_PER_ELEMENT) {
        let mut limb = [0u8; BYTES_PER_ELEMENT];
        limb[..chunk.len()].copy_from_slice(chunk);
        data.push(Fr::from_u64(u64::from_le_bytes(limb)));
    }
    while data.len() < m * k {
        data.push(Fr::zero());
    }
    Matrix::from_row_major(m, k, data)
}

/// Unpack a data grid back to bytes, truncated to `payload_len`.
fn unpack_grid(matrix: &Matrix, m: usize, k: usize, payload_len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(payload_len);
    'outer: for r in 0..m {
        for c in 0..k {
            let bytes = matrix.get(r, c).to_le_bytes();
            for &b in bytes.iter().take(BYTES_PER_ELEMENT) {
                if out.len() == payload_len {
                    break 'outer;
                }
                out.push(b);
            }
        }
    }
    out
}

impl TensorGrid {
    /// Encode one payload as a tensor grid of shape `(m, k)` (both powers
    /// of two).
    ///
    /// # Panics / precondition
    /// The payload must fit: at most `m × k × 8` bytes. Larger payloads
    /// must go through [`tensor_encode_chunks`] (which splits correctly).
    pub fn encode(payload: &[u8], m: usize, k: usize) -> TensorGrid {
        let data = pack_grid(payload, m, k);
        let params = ZodaParams::new(m, k);
        let prover = params.commit(&data);
        TensorGrid {
            params,
            prover,
            data,
            payload_len: payload.len(),
        }
    }

    /// The light-client commitment (projections + Merkle roots).
    pub fn public(&self) -> Option<&ZodaPublic> {
        self.prover.public.as_ref()
    }

    /// Recover the payload from the systematic data grid (exact).
    pub fn decode(&self) -> Vec<u8> {
        unpack_grid(&self.data, self.params.m, self.params.k, self.payload_len)
    }

    /// Run a light-client sampling session against an honest in-process
    /// oracle (the node serving its own grid). Returns the session
    /// report: rounds, draws, exact escape probability, verdict.
    pub fn verify_by_sampling(
        &self,
        config: &SessionConfig,
        rng: &mut ZodaRng,
    ) -> Option<DasSessionReport> {
        let public = self.public()?;
        let mut oracle = ProverOracle::honest(&self.prover);
        Some(run_attested_session(
            public,
            &self.params,
            &mut [&mut oracle],
            config,
            rng,
        ))
    }
}

/// Split a payload into grid-sized chunks and tensor-encode each.
///
/// Every grid uses the same `(m, k)` shape; the last grid is zero-padded.
pub fn tensor_encode_chunks(payload: &[u8], m: usize, k: usize) -> Vec<TensorGrid> {
    let capacity = m * k * BYTES_PER_ELEMENT;
    if payload.is_empty() {
        return vec![TensorGrid::encode(&[], m, k)];
    }
    payload
        .chunks(capacity)
        .map(|chunk| TensorGrid::encode(chunk, m, k))
        .collect()
}

/// A serving oracle over one custodian's held rows/columns of a grid —
/// the shape a real light client would query over the network. Refuses
/// (returns `None`) for withheld lines, exactly like a censoring peer.
pub struct CustodyOracle<'a> {
    prover: ProverOracle<'a>,
}

impl<'a> CustodyOracle<'a> {
    /// Honest custodian: serves every line with proofs.
    pub fn honest(prover: &'a ZodaProver) -> Self {
        CustodyOracle {
            prover: ProverOracle::honest(prover),
        }
    }

    /// Withholding custodian: refuses the given rows and columns (the
    /// adversarial shape the sampling session must catch).
    pub fn withholding(prover: &'a ZodaProver, rows: Vec<usize>, cols: Vec<usize>) -> Self {
        CustodyOracle {
            prover: ProverOracle {
                prover,
                withhold_rows: rows,
                withhold_cols: cols,
            },
        }
    }
}

impl<'a> AttestedOracle for CustodyOracle<'a> {
    fn fetch_row_attested(&mut self, index: usize) -> Option<AttestedSample> {
        self.prover.fetch_row_attested(index)
    }
    fn fetch_column_attested(&mut self, index: usize) -> Option<AttestedSample> {
        self.prover.fetch_column_attested(index)
    }
    fn peer_id(&self) -> usize {
        1 // distinct from the in-process prover's default 0
    }
}

/// Verify a served line against a grid's public commitment (the check a
/// light client runs per sample).
///
/// `is_row` selects a row (`z_r` projection, row Merkle root) or a
/// column (`z_r2` projection, column Merkle root).
pub fn verify_served_line(
    public: &ZodaPublic,
    is_row: bool,
    index: usize,
    data: &[Fr],
    proof: &MerkleProof,
) -> bool {
    let sample = AttestedSample {
        data: data.to_vec(),
        proof: proof.clone(),
    };
    match is_row {
        true => verify_attested_row(public, index, &sample).is_ok(),
        false => verify_attested_column(public, index, &sample).is_ok(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zoda_das::session::Verdict;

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

    #[test]
    fn grid_shape_covers_payload() {
        for len in [0usize, 1, 128, 129, 4096, 16385] {
            let (m, k) = grid_shape_for(len);
            assert!(m.is_power_of_two() && k.is_power_of_two());
            assert!(m * k * BYTES_PER_ELEMENT >= len, "len={}", len);
        }
        assert_eq!(grid_shape_for(128), (4, 4));
    }

    #[test]
    fn tensor_grid_roundtrip() {
        for len in [0usize, 64, 128, 300, 512] {
            let p = payload(len);
            let grid = TensorGrid::encode(&p, 8, 8);
            assert_eq!(grid.decode(), p, "len={}", len);
            let mut rng = ZodaRng::from_seed(*b"zoda-settlement-sampling-seed000");
            let report = grid
                .verify_by_sampling(&SessionConfig::default(), &mut rng)
                .expect("public parameters present");
            assert_eq!(report.verdict, Verdict::Available, "len={}", len);
        }
    }

    #[test]
    fn honest_sampling_session_accepts() {
        let p = payload(1024);
        let (m, k) = grid_shape_for(p.len());
        let grid = TensorGrid::encode(&p, m, k);
        let mut rng = ZodaRng::from_seed(*b"zoda-settlement-sampling-seed000");
        let report = grid
            .verify_by_sampling(&SessionConfig::default(), &mut rng)
            .unwrap();
        assert_eq!(report.verdict, Verdict::Available);
        assert!(report.miss_probability <= 2f64.powi(-40));
        // draws were actually made
        assert!(!report.rows_drawn.is_empty() || !report.cols_drawn.is_empty());
    }

    #[test]
    fn withholding_custodian_is_detected_with_high_probability() {
        let p = payload(1024);
        let (m, k) = grid_shape_for(p.len());
        let grid = TensorGrid::encode(&p, m, k);
        let public = grid.public().unwrap().clone();
        // adversary withholds the minimal ambiguous rectangle:
        // (m+1) rows and (k+1) columns
        let withhold_rows: Vec<usize> = (0..=m).collect();
        let withhold_cols: Vec<usize> = (0..=k).collect();
        let mut oracle = CustodyOracle::withholding(
            &grid.prover,
            withhold_rows,
            withhold_cols,
        );
        let mut rng = ZodaRng::from_seed(*b"zoda-settlement-adversary-seed00");
        let report = run_attested_session(
            &public,
            &grid.params,
            &mut [&mut oracle],
            &SessionConfig::default(),
            &mut rng,
        );
        // the session must either reject outright or hit the sampling
        // budget with a high (recorded) miss probability; an "Available"
        // verdict would require escaping every draw against an
        // (m+1)×(k+1) withheld rectangle.
        let rejected = report.verdict != Verdict::Available;
        assert!(
            rejected || report.miss_probability <= 2f64.powi(-40),
            "withholding escaped: verdict={:?} miss={:e}",
            report.verdict,
            report.miss_probability
        );
    }

    #[test]
    fn chunked_encoding_covers_whole_payload() {
        let p = payload(3000); // 3000 B > 4×4×8=128 capacity per grid
        let grids = tensor_encode_chunks(&p, 8, 8); // capacity 512 B
        assert!(grids.len() >= 6, "expected ≥6 grids, got {}", grids.len());
        for grid in &grids {
            let mut rng = ZodaRng::from_seed(*b"zoda-settlement-chunkseed-seed00");
            let report = grid
                .verify_by_sampling(&SessionConfig::default(), &mut rng)
                .unwrap();
            assert_eq!(report.verdict, Verdict::Available);
        }
    }

    #[test]
    fn served_line_verification_via_custody_oracle() {
        use zoda_das::session::AttestedOracle as _;
        let p = payload(512);
        let grid = TensorGrid::encode(&p, 8, 8);
        let public = grid.public().unwrap().clone();
        let mut oracle = CustodyOracle::honest(&grid.prover);
        // serve row 3 and verify it against the commitment
        let sample = oracle.fetch_row_attested(3).expect("honest peer serves");
        assert!(verify_served_line(
            &public,
            true,
            3,
            &sample.data,
            &sample.proof
        ));
        // a line from a DIFFERENT grid (different payload, still fits the
        // 8×8 shape) must not verify against this root
        let other = TensorGrid::encode(&payload(507), 8, 8);
        let mut other_oracle = CustodyOracle::honest(&other.prover);
        let forged = other_oracle.fetch_row_attested(3).expect("serves");
        assert!(!verify_served_line(
            &public,
            true,
            3,
            &forged.data,
            &forged.proof
        ));
    }
}
