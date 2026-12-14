//! L1 anchor cadence — root amortization for the settlement DA layer.
//!
//! The design decision this module encodes: **L1 is a notary, not a
//! store.** Settlement batches are RS-erasure-coded into shards and held
//! by the custodian committee ([`crate::pipeline`]); the L1 blob queue
//! only receives one small *anchor* per cadence window. The anchor
//! Merkle-commits to every batch commitment in its window and *chains* to
//! the previous anchor, so the full settlement history is tamper-evident
//! from genesis, and a single long-term post-quantum signature amortizes
//! over `cadence` batches.
//!
//! Two anchor signature schemes are supported, switchable per ledger:
//!
//! - [`AnchorScheme::SlhDsa`] (FIPS 205, SLH-DSA-SHA2-128s): the
//!   conservative stateless choice — ~7.9 KB signatures, ~124 B/batch
//!   amortized at cadence 64.
//! - [`AnchorScheme::WotsC`] (zoda-wots, keyed BLAKE3 hash chains): the
//!   swap-in successor — a **288 B** auth payload and a 32 B key
//!   commitment per anchor, amortizing to **~6.2 B/batch** at cadence 64
//!   (a further 20× reduction), signed and verified through the 16-lane
//!   AVX-512 BLAKE3 engine. WOTS+C is *stateful*: one anchor = one
//!   counter, and the counter advances monotonically with the anchor
//!   `height` — the rollover discipline the ledger enforces by
//!   construction.
//!
//! ```text
//! batch b1..bN (per batch: Merkle root over shards, 32 B)   ──► window
//! window w_i = Merkle root over batch commitments            ──► 32 B
//! chain hash c_i = H(prev_chain ‖ w_i ‖ height ‖ count)      ──► 32 B
//! L1 anchor = (c_i, w_i, height, count, pk, signature)       ──► 396 B (WOTS+C)
//!                                                            ──► 7,964 B (SLH-DSA)
//! ```
//!
//! WOTS+C chain trust model: a standalone [`L1Anchor::verify`] checks
//! the signature against the anchor's own declared key state (`label ‖
//! K_c`). Full state continuity — each anchor's `K_c` matching the
//! `K_{c+1}` committed by its predecessor, from `K_0` — is checked by
//! [`verify_chain`].

use crate::pipeline::ShardedBatch;
use zoda_math::blake3::hash as blake3_hash;
use zoda_math::merkle::MerkleTree;
use zoda_stdpq::hashsign::{verify as verify_anchor_sig, AnchorSigner};
use zoda_wots::{Account, HashChainAuth, VerifyItem, verify_one};

/// Domain tag for L1 anchor signatures (bound via `ZODA_DA_DOMAIN`).
pub const ANCHOR_DOMAIN: &str = "l1-anchor/v1";

/// Default batches per L1 anchor (the amortization window).
pub const DEFAULT_ANCHOR_CADENCE: usize = 64;

/// SLH-DSA-SHA2-128s signature length (NIST FIPS 205).
pub const SLH_DSA_128S_SIG_LEN: usize = 7_856;

/// WOTS+C steady-state auth length (next-key-hash + 272 B signature).
pub const WOTS_C_AUTH_LEN: usize = 288;

/// The anchor long-term signature scheme.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum AnchorScheme {
    /// SLH-DSA-SHA2-128s (FIPS 205): stateless, conservative.
    SlhDsa,
    /// WOTS+C keyed-BLAKE3 hash chains: 288 B auth, counter = anchor
    /// height. **This is the swapped-in default** for new ledgers.
    #[default]
    WotsC,
}

/// The 32-byte WOTS+C message an anchor signs: BLAKE3(domain ‖ payload).
fn wots_anchor_message(payload: &[u8; 76]) -> [u8; 32] {
    let mut buf = Vec::with_capacity(ANCHOR_DOMAIN.len() + payload.len());
    buf.extend_from_slice(ANCHOR_DOMAIN.as_bytes());
    buf.extend_from_slice(payload);
    blake3_hash(&buf)
}

/// Genesis chain tip: domain-separated hash, so chains never mix with
/// user-chosen constants.
fn genesis_chain() -> [u8; 32] {
    zoda_math::sha256::sha256(b"zoda-anchor-genesis/v1")
}

/// Per-batch commitment recorded in the anchor window.
///
/// Canonical 104-byte encoding: batch id, shard Merkle root, k, n, payload
/// length.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BatchCommitment {
    /// Batch identifier.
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
    /// Anchor sequence number (0, 1, 2, …) — also the WOTS+C counter.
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
    /// Long-term signature scheme for this anchor.
    pub scheme: AnchorScheme,
    /// Scheme-dependent signature (SLH-DSA: 7,856 B; WOTS+C: 288 B auth).
    pub signature: Vec<u8>,
    /// Scheme-dependent signer commitment (SLH-DSA: 32 B vk;
    /// WOTS+C: `label ‖ K_height`, 32 B).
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
        zoda_math::sha256::sha256(&buf)
    }

    /// Full self-verification: chain linkage recomputes and the
    /// long-term signature checks against the signer's declared key
    /// commitment.
    pub fn verify(&self) -> bool {
        if self.recompute_chain_hash() != self.chain_hash {
            return false;
        }
        let payload = self.signed_payload();
        match self.scheme {
            AnchorScheme::SlhDsa => verify_anchor_sig(
                &self.signer_pk,
                ANCHOR_DOMAIN,
                &payload,
                &self.signature,
            )
            .is_ok(),
            AnchorScheme::WotsC => {
                let Some(auth) = HashChainAuth::from_bytes(&self.signature) else {
                    return false;
                };
                if self.signer_pk.len() != 32 {
                    return false;
                }
                let mut label = [0u8; 16];
                label.copy_from_slice(&self.signer_pk[..16]);
                let mut expected_key_hash = [0u8; 16];
                expected_key_hash.copy_from_slice(&self.signer_pk[16..32]);
                let msg = wots_anchor_message(&payload);
                let item = VerifyItem {
                    label,
                    counter: self.height,
                    next_key_hash: auth.next_key_hash,
                    expected_key_hash,
                    msg: &msg,
                    sig: &auth.sig,
                };
                verify_one(&item)
            }
        }
    }

    /// The `K_{c+1}` commitment carried by a WOTS+C anchor's auth payload
    /// (the expected key state of the *next* anchor).
    pub fn wots_next_key_hash(&self) -> Option<[u8; 16]> {
        if self.scheme != AnchorScheme::WotsC {
            return None;
        }
        HashChainAuth::from_bytes(&self.signature).map(|auth| auth.next_key_hash)
    }

    /// Bytes actually posted to L1 for this anchor (chain hash, window
    /// root, height, count, pk, signature — the batch list is
    /// reconstructible from the chain and is not posted).
    pub fn anchor_wire_size(&self) -> usize {
        32 + 32 + 8 + 4 + self.signer_pk.len() + self.signature.len()
    }
}

/// Verify a sequence of anchors as one chain: linkage, per-anchor
/// signatures, and (for WOTS+C) key-state continuity — anchor `i+1`'s
/// declared `K_c` must equal the `K_{c+1}` committed by anchor `i`, with
/// anchor 0's declared `K_0` as the trust root. Heights must be
/// consecutive and the scheme uniform.
pub fn verify_chain(anchors: &[L1Anchor]) -> bool {
    if anchors.is_empty() {
        return true;
    }
    let scheme = anchors[0].scheme;
    let mut expected_pk: Option<Vec<u8>> = None; // SLH: constant pk
    let mut expected_next_key: Option<[u8; 16]> = None; // WOTS: K_{c+1}
    for (i, anchor) in anchors.iter().enumerate() {
        if anchor.scheme != scheme || anchor.height != i as u64 {
            return false;
        }
        if anchor.prev_chain != if i == 0 {
            genesis_chain()
        } else {
            anchors[i - 1].chain_hash
        } {
            return false;
        }
        match scheme {
            AnchorScheme::SlhDsa => {
                if let Some(pk) = &expected_pk {
                    if anchor.signer_pk != *pk {
                        return false;
                    }
                } else {
                    expected_pk = Some(anchor.signer_pk.clone());
                }
            }
            AnchorScheme::WotsC => {
                if anchor.signer_pk.len() != 32 {
                    return false;
                }
                let mut key_state = [0u8; 16];
                key_state.copy_from_slice(&anchor.signer_pk[16..32]);
                if let Some(next) = expected_next_key {
                    if key_state != next {
                        return false;
                    }
                }
                match anchor.wots_next_key_hash() {
                    Some(next) => expected_next_key = Some(next),
                    None => return false,
                }
            }
        }
        if !anchor.verify() {
            return false;
        }
    }
    true
}

/// The rolling anchor state machine driven by the settlement loop.
pub struct AnchorLedger {
    cadence: usize,
    chain_tip: [u8; 32],
    height: u64,
    scheme: AnchorScheme,
    signer: AnchorSigner,
    wots: Option<Account>,
    window: Vec<BatchCommitment>,
    batches_seen: u64,
    anchors_emitted: u64,
    l1_bytes_posted: u64,
    last_anchor_wire: usize,
}

impl AnchorLedger {
    /// Fresh ledger with a fresh SLH-DSA anchor signer (the legacy,
    /// conservative scheme).
    ///
    /// `cadence` is the number of settlement batches amortized under one
    /// L1 anchor; must be ≥ 1.
    pub fn new(cadence: usize) -> Self {
        assert!(cadence >= 1, "anchor cadence must be at least 1");
        AnchorLedger {
            cadence,
            chain_tip: genesis_chain(),
            height: 0,
            scheme: AnchorScheme::SlhDsa,
            signer: AnchorSigner::generate(),
            wots: None,
            window: Vec::with_capacity(cadence),
            batches_seen: 0,
            anchors_emitted: 0,
            l1_bytes_posted: 0,
            last_anchor_wire: 0,
        }
    }

    /// Fresh ledger signing anchors with WOTS+C over the given account —
    /// the swapped-in scheme (288 B auth per anchor, counter = height).
    pub fn with_wots(cadence: usize, account: Account) -> Self {
        let mut l = AnchorLedger::new(cadence);
        l.scheme = AnchorScheme::WotsC;
        l.wots = Some(account);
        l
    }

    /// The ledger's anchor signature scheme.
    pub fn scheme(&self) -> AnchorScheme {
        self.scheme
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
        let chain_hash = zoda_math::sha256::sha256(&buf);

        let mut payload = [0u8; 76];
        payload[..32].copy_from_slice(&chain_hash);
        payload[32..64].copy_from_slice(&window_root);
        payload[64..72].copy_from_slice(&height.to_le_bytes());
        payload[72..76].copy_from_slice(&count.to_le_bytes());

        let (signature, signer_pk) = match self.scheme {
            AnchorScheme::SlhDsa => {
                let signature = self.signer.sign(ANCHOR_DOMAIN, &payload);
                let signer_pk = self.signer.public_key();
                (signature, signer_pk)
            }
            AnchorScheme::WotsC => {
                let account = self.wots.as_ref().expect("WOTS+C ledger has an account");
                let msg = wots_anchor_message(&payload);
                let auth = account.sign_auth(height, &msg);
                let mut signer_pk = Vec::with_capacity(32);
                signer_pk.extend_from_slice(&account.label());
                signer_pk.extend_from_slice(&account.key_hash(height));
                let signature = auth.to_bytes().to_vec();
                (signature, signer_pk)
            }
        };

        let anchor = L1Anchor {
            height,
            prev_chain,
            window_root,
            chain_hash,
            batches: std::mem::take(&mut self.window),
            scheme: self.scheme,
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

    // ---- WOTS+C anchor swap ----

    fn wots_ledger(cadence: usize) -> AnchorLedger {
        AnchorLedger::with_wots(cadence, zoda_wots::Account::from_seed(0xA11CE))
    }

    #[test]
    fn wots_anchors_sign_and_verify() {
        let mut ledger = wots_ledger(2);
        assert!(ledger.push(&sharded(64)).is_none());
        let a0 = ledger.push(&sharded(64)).expect("second batch emits");
        assert_eq!(a0.scheme, AnchorScheme::WotsC);
        assert_eq!(a0.signature.len(), WOTS_C_AUTH_LEN);
        assert_eq!(a0.signer_pk.len(), 32);
        assert!(a0.verify(), "WOTS+C anchor 0 self-verifies");
        assert!(ledger.push(&sharded(64)).is_none());
        let a1 = ledger.push(&sharded(64)).expect("fourth batch emits");
        assert!(a1.verify(), "WOTS+C anchor 1 self-verifies");
        // anchor 1 advances to the K_1 committed by anchor 0
        assert_eq!(a1.signer_pk[16..32], a0.wots_next_key_hash().unwrap());
    }

    #[test]
    fn wots_anchor_wire_size_and_amortization() {
        let cadence = 64;
        let mut ledger = wots_ledger(cadence);
        for _ in 0..cadence {
            ledger.push(&sharded(256));
        }
        // 76 B header + 32 B pk + 288 B auth = 396 B per anchor
        assert_eq!(ledger.last_anchor_wire_size(), 396);
        let per_batch = ledger.amortized_l1_bytes_per_batch();
        assert!(
            per_batch < 8.0,
            "expected ≤ 6.2 B/batch amortized at cadence 64, got {}",
            per_batch
        );
    }

    #[test]
    fn wots_chain_verifies_with_state_continuity() {
        let mut ledger = wots_ledger(1);
        let anchors: Vec<L1Anchor> = (0..5)
            .map(|_| ledger.push(&sharded(48)).expect("cadence 1 emits"))
            .collect();
        assert!(verify_chain(&anchors), "full chain verifies");
        assert_eq!(anchors[4].signer_pk[16..32], anchors[3].wots_next_key_hash().unwrap());
        // breaking the middle anchor's declared key state breaks the chain
        let mut broken = anchors.clone();
        broken[2].signer_pk[16] ^= 0x01;
        assert!(!verify_chain(&broken), "forged key state detected");
        // skipping an anchor breaks linkage
        let mut skipped: Vec<L1Anchor> = anchors.clone();
        skipped.remove(2);
        assert!(!verify_chain(&skipped));
        // SLH chain also verifies through the generic verifier
        let mut slh = AnchorLedger::new(1);
        let slh_anchors: Vec<L1Anchor> = (0..3)
            .map(|_| slh.push(&sharded(48)).expect("cadence 1 emits"))
            .collect();
        assert!(verify_chain(&slh_anchors));
    }

    #[test]
    fn wots_tampered_signature_and_payload_rejected() {
        let mut ledger = wots_ledger(1);
        let mut anchor = ledger.push(&sharded(32)).expect("cadence 1 emits");
        anchor.signature[40] ^= 0xFF;
        assert!(!anchor.verify());
        let mut ledger2 = wots_ledger(1);
        let mut anchor2 = ledger2.push(&sharded(32)).expect("cadence 1 emits");
        anchor2.chain_hash[0] ^= 0x01;
        assert!(!anchor2.verify());
    }

    #[test]
    fn wots_counter_uses_anchor_height() {
        // each anchor signs at counter = height: the same account, used by
        // two ledgers at disjoint heights, must never reuse a counter.
        let mut ledger = wots_ledger(1);
        let a = ledger.push(&sharded(16)).expect("emits");
        let b = ledger.push(&sharded(16)).expect("emits");
        assert_ne!(a.signer_pk[16..32], b.signer_pk[16..32]);
        assert_ne!(a.wots_next_key_hash(), b.wots_next_key_hash());
    }
}
