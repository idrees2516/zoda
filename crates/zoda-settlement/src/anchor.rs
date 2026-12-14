//! L1 anchor cadence — root amortization for the settlement DA layer.
//!
//! The design decision this module encodes: **L1 is a notary, not a
//! store.** Settlement batches are RS-erasure-coded into shards and held
//! by the custodian committee ([`crate::pipeline`]); the L1 blob queue
//! only receives one small *anchor* per cadence window. The anchor
//! Merkle-commits to every batch commitment in its window and *chains* to
//! the previous anchor, so the full settlement history is tamper-evident
//! from genesis, and a single SLH-DSA-128s (FIPS 205) signature amortizes
//! over `cadence` batches.
//!
//! ```text
//! batch b1..bN (per batch: Merkle root over shards, 32 B)   ──► window
//! window w_i = Merkle root over batch commitments            ──► 32 B
//! chain hash c_i = H(prev_chain ‖ w_i ‖ height ‖ count)     ──► 32 B
//! L1 anchor = (c_i, w_i, height, count, SLH-DSA-128s sig)   ──► ~7.9 KB
//! ```
//!
//! Amortization at the default cadence of 64 batches: 7,964 B anchor /
//! 64 batches ≈ **124 B of L1 data per settlement batch**, versus the
//! 131,072 B blob that raw posting would need — a ~1,055× reduction in
//! L1 footprint per batch, with a post-quantum long-term signature on
//! every anchor.

use crate::pipeline::ShardedBatch;
use zoda_math::merkle::MerkleTree;
use zoda_math::sha256::sha256;
use zoda_stdpq::hashsign::{verify as verify_anchor_sig, AnchorSigner};

/// Domain tag for L1 anchor signatures (bound via `ZODA_DA_DOMAIN`).
pub const ANCHOR_DOMAIN: &str = "l1-anchor/v1";

/// Default batches per L1 anchor (the amortization window).
pub const DEFAULT_ANCHOR_CADENCE: usize = 64;

/// SLH-DSA-SHA2-128s signature length (NIST FIPS 205).
pub const SLH_DSA_128S_SIG_LEN: usize = 7_856;

/// Genesis chain tip: domain-separated hash, so chains never mix with
/// user-chosen constants.
fn genesis_chain() -> [u8; 32] {
    sha256(b"zoda-anchor-genesis/v1")
}

/// Per-batch commitment recorded in the anchor window.
///
/// Canonical 104-byte encoding: batch id, shard Merkle root, k, n, payload
/// length.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BatchCommitment {
    /// SHA-256 batch identifier.
    pub batch_id: [u8; 32],
    /// Merkle root over the batch's erasure shards.
    pub merkle_root: [u8; 32],
    /// RS data shards.
    pub k: u32,
    /// RS total shards.
    pub n: u32,
    /// Payload length in bytes.
    pub data_len: u32,
}

impl BatchCommitment {
    /// Extract the commitment of an encoded batch.
    pub fn of(sharded: &ShardedBatch) -> Self {
        BatchCommitment {
            batch_id: sharded.batch_id,
            merkle_root: sharded.merkle_root,
            k: sharded.config.k as u32,
            n: sharded.config.n as u32,
            data_len: sharded.data_len as u32,
        }
    }

    /// Canonical little-endian encoding (104 bytes).
    pub fn to_bytes(&self) -> [u8; 104] {
        let mut out = [0u8; 104];
        out[..32].copy_from_slice(&self.batch_id);
        out[32..64].copy_from_slice(&self.merkle_root);
        out[64..68].copy_from_slice(&self.k.to_le_bytes());
        out[68..72].copy_from_slice(&self.n.to_le_bytes());
        out[72..76].copy_from_slice(&self.data_len.to_le_bytes());
        out
    }
}

/// One amortized L1 anchor: the only artifact that touches the blob queue.
#[derive(Clone, Debug)]
pub struct L1Anchor {
    /// Anchor sequence number (0, 1, 2, …).
    pub height: u64,
    /// Chain hash of the previous anchor (`prev_chain` of the genesis is
    /// the domain-separated genesis constant).
    pub prev_chain: [u8; 32],
    /// Merkle root over this window's batch commitments.
    pub window_root: [u8; 32],
    /// `H(prev_chain ‖ window_root ‖ height ‖ count)` — the chaining value.
    pub chain_hash: [u8; 32],
    /// Batch commitments covered by this anchor.
    pub batches: Vec<BatchCommitment>,
    /// SLH-DSA-128s signature over the signed payload.
    pub signature: Vec<u8>,
    /// Serialized SLH-DSA verifying key (32 bytes).
    pub signer_pk: Vec<u8>,
}

impl L1Anchor {
    /// The byte payload covered by the signature.
    pub fn signed_payload(&self) -> [u8; 76] {
        let mut out = [0u8; 76];
        out[..32].copy_from_slice(&self.chain_hash);
        out[32..64].copy_from_slice(&self.window_root);
        out[64..72].copy_from_slice(&self.height.to_le_bytes());
        out[72..76].copy_from_slice(&(self.batches.len() as u32).to_le_bytes());
        out
    }

    /// Recompute the chain hash from the link fields.
    pub fn recompute_chain_hash(&self) -> [u8; 32] {
        let mut buf = Vec::with_capacity(76);
        buf.extend_from_slice(&self.prev_chain);
        buf.extend_from_slice(&self.window_root);
        buf.extend_from_slice(&self.height.to_le_bytes());
        buf.extend_from_slice(&(self.batches.len() as u32).to_le_bytes());
        sha256(&buf)
    }

    /// Full self-verification: chain linkage recomputes and the SLH-DSA
    /// signature checks against the signer's public key.
    pub fn verify(&self) -> bool {
        if self.recompute_chain_hash() != self.chain_hash {
            return false;
        }
        let payload = self.signed_payload();
        verify_anchor_sig(
            &self.signer_pk,
            ANCHOR_DOMAIN,
            &payload,
            &self.signature,
        )
        .is_ok()
    }

    /// Bytes actually posted to L1 for this anchor (chain hash, window
    /// root, height, count, pk, signature — the batch list is
    /// reconstructible from the chain and is not posted).
    pub fn anchor_wire_size(&self) -> usize {
        32 + 32 + 8 + 4 + self.signer_pk.len() + self.signature.len()
    }
}

/// The rolling anchor state machine driven by the settlement loop.
pub struct AnchorLedger {
    cadence: usize,
    chain_tip: [u8; 32],
    height: u64,
    signer: AnchorSigner,
    window: Vec<BatchCommitment>,
    batches_seen: u64,
    anchors_emitted: u64,
    l1_bytes_posted: u64,
    last_anchor_wire: usize,
}

impl AnchorLedger {
    /// Fresh ledger with a fresh SLH-DSA anchor signer.
    ///
    /// `cadence` is the number of settlement batches amortized under one
    /// L1 anchor; must be ≥ 1.
    pub fn new(cadence: usize) -> Self {
        assert!(cadence >= 1, "anchor cadence must be at least 1");
        AnchorLedger {
            cadence,
            chain_tip: genesis_chain(),
            height: 0,
            signer: AnchorSigner::generate(),
            window: Vec::with_capacity(cadence),
            batches_seen: 0,
            anchors_emitted: 0,
            l1_bytes_posted: 0,
            last_anchor_wire: 0,
        }
    }

    /// Ledger over an externally provisioned signer (HSM path).
    pub fn with_signer(cadence: usize, signer: AnchorSigner) -> Self {
        let mut l = AnchorLedger::new(cadence);
        l.signer = signer;
        l
    }

    /// Record one settled batch. Emits an [`L1Anchor`] exactly when the
    /// window fills (the amortization cadence).
    pub fn push(&mut self, sharded: &ShardedBatch) -> Option<L1Anchor> {
        self.batches_seen += 1;
        self.window.push(BatchCommitment::of(sharded));
        if self.window.len() < self.cadence {
            return None;
        }
        let leaves: Vec<Vec<u8>> = self
            .window
            .iter()
            .map(|c| c.to_bytes().to_vec())
            .collect();
        let window_root = MerkleTree::build(&leaves).root().expect("nonempty window");
        let prev_chain = self.chain_tip;
        let height = self.height;
        let count = self.window.len() as u32;
        let mut buf = Vec::with_capacity(76);
        buf.extend_from_slice(&prev_chain);
        buf.extend_from_slice(&window_root);
        buf.extend_from_slice(&height.to_le_bytes());
        buf.extend_from_slice(&count.to_le_bytes());
        let chain_hash = sha256(&buf);

        let mut payload = [0u8; 76];
        payload[..32].copy_from_slice(&chain_hash);
        payload[32..64].copy_from_slice(&window_root);
        payload[64..72].copy_from_slice(&height.to_le_bytes());
        payload[72..76].copy_from_slice(&count.to_le_bytes());
        let signature = self.signer.sign(ANCHOR_DOMAIN, &payload);
        let signer_pk = self.signer.public_key();

        let anchor = L1Anchor {
            height,
            prev_chain,
            window_root,
            chain_hash,
            batches: std::mem::take(&mut self.window),
            signature,
            signer_pk,
        };
        self.chain_tip = anchor.chain_hash;
        self.height += 1;
        self.anchors_emitted += 1;
        self.last_anchor_wire = anchor.anchor_wire_size();
        self.l1_bytes_posted += self.last_anchor_wire as u64;
        Some(anchor)
    }

    /// Anchor sequence height (number of anchors emitted so far).
    pub fn height(&self) -> u64 {
        self.height
    }

    /// Current chain tip (the chaining value the next anchor must commit to).
    pub fn chain_tip(&self) -> [u8; 32] {
        self.chain_tip
    }

    /// Batches recorded since genesis.
    pub fn batches_seen(&self) -> u64 {
        self.batches_seen
    }

    /// Total bytes posted to L1 across all emitted anchors.
    pub fn l1_bytes_posted(&self) -> u64 {
        self.l1_bytes_posted
    }

    /// Amortized L1 bytes per settled batch (0 before the first anchor).
    pub fn amortized_l1_bytes_per_batch(&self) -> f64 {
        if self.batches_seen == 0 {
            return 0.0;
        }
        self.l1_bytes_posted as f64 / self.batches_seen as f64
    }

    /// Wire size of the most recent anchor (for cost accounting).
    pub fn last_anchor_wire_size(&self) -> usize {
        self.last_anchor_wire
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::{SettlementBatch, ShardedBatch};
    use crate::rs::RsConfig;

    fn sharded(len: usize) -> ShardedBatch {
        let payload: Vec<u8> = (0..len).map(|i| (i % 251) as u8).collect();
        ShardedBatch::encode(&SettlementBatch::new(payload), RsConfig::new(4, 8))
    }

    #[test]
    fn anchor_emitted_exactly_at_cadence() {
        let mut ledger = AnchorLedger::new(4);
        assert!(ledger.push(&sharded(64)).is_none());
        assert!(ledger.push(&sharded(64)).is_none());
        assert!(ledger.push(&sharded(64)).is_none());
        let anchor = ledger.push(&sharded(64)).expect("fourth batch emits");
        assert_eq!(anchor.batches.len(), 4);
        assert_eq!(anchor.height, 0);
        // none again until the next window fills
        assert!(ledger.push(&sharded(64)).is_none());
    }

    #[test]
    fn chain_links_and_verifies() {
        let mut ledger = AnchorLedger::new(2);
        assert!(ledger.push(&sharded(32)).is_none(), "window not full");
        let a0 = ledger.push(&sharded(32)).expect("second batch emits");
        assert!(ledger.push(&sharded(32)).is_none());
        let a1 = ledger.push(&sharded(32)).expect("fourth batch emits");
        assert_eq!(a0.height, 0);
        assert_eq!(a1.height, 1);
        assert_eq!(a1.prev_chain, a0.chain_hash, "anchors chain");
        assert!(a0.verify(), "anchor 0 self-verifies");
        assert!(a1.verify(), "anchor 1 self-verifies");
        assert_eq!(ledger.chain_tip(), a1.chain_hash);
    }

    #[test]
    fn tampered_anchor_fails() {
        let mut ledger = AnchorLedger::new(1);
        let mut anchor = ledger.push(&sharded(16)).expect("cadence 1 emits");
        anchor.window_root[0] ^= 0x01;
        assert!(!anchor.verify(), "broken window root breaks the chain hash");
        let mut ledger2 = AnchorLedger::new(1);
        let mut anchor2 = ledger2.push(&sharded(16)).expect("cadence 1 emits");
        anchor2.signature[10] ^= 0xFF;
        assert!(!anchor2.verify(), "broken signature fails");
    }

    #[test]
    fn amortization_beats_raw_blob_posting() {
        let cadence = 64;
        let mut ledger = AnchorLedger::new(cadence);
        for _ in 0..cadence {
            ledger.push(&sharded(256));
        }
        let per_batch = ledger.amortized_l1_bytes_per_batch();
        // amortized L1 bytes per batch must be far below one raw blob
        assert!(
            per_batch < 512.0,
            "expected amortized anchor ≤ 512 B/batch, got {}",
            per_batch
        );
        // and the SLH-DSA signature dominates the anchor
        assert_eq!(
            ledger.last_anchor_wire_size(),
            32 + 32 + 8 + 4 + 32 + SLH_DSA_128S_SIG_LEN
        );
    }

    #[test]
    fn batch_commitment_encoding_roundtrip() {
        let s = sharded(100);
        let c = BatchCommitment::of(&s);
        assert_eq!(c.batch_id, s.batch_id);
        assert_eq!(c.merkle_root, s.merkle_root);
        assert_eq!(c.to_bytes().len(), 104);
    }
}
