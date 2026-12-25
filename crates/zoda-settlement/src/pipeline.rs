//! End-to-end settlement DA pipeline: bytes ⇄ erasure shards ⇄ custody.
//!
//! The L1 blob bottleneck (a shared, capped resource — roughly 6–14 blobs
//! of 128 KiB per 12 s slot, i.e. ~64–150 KB/s aggregate for *all*
//! rollups) is broken by making L1 a *cache*, not the store:
//!
//! 1. a settlement batch is RS-encoded into `n` shards (any `k` suffice);
//! 2. shards are distributed to a custodian committee — each shard
//!    ML-KEM-sealed (ChaCha20-Poly1305) to its custodian;
//! 3. custodians return ML-DSA custody attestations; ≥ `threshold`
//!    distinct ones form an availability certificate;
//! 4. only a rolling digest of shard *commitments* (Merkle roots) is posted
//!    to L1, amortized across many batches — shards themselves go to the
//!    committee (or any external DA like EigenDA), never to the blob queue;
//! 5. anyone reconstructs by gathering `k` shards from custodians and
//!    running RS decode.
//!
//! The byte ⇄ field-element mapping is a 31/32 bit-packing (each field
//! element holds 31 bits of payload, values stay `< P`).

#[cfg(test)]
use crate::field;
use crate::rs::{decode as rs_decode, encode as rs_encode, RsConfig};
use zoda_math::blake3::{hash as blake3_hash, hash_x16};
use zoda_math::merkle::{verify_leaf, MerkleProof, MerkleTree};
use zoda_stdpq::cert::{
    AvailabilityCertificate, CertificateSet, CustodyAttestation, QuorumResult,
};
use zoda_stdpq::identity::NodeIdentity;
use zoda_stdpq::seal::{self, CustodianKeys, SealedMessage};

/// Domain prefix for batch identifiers.
const BATCH_DOMAIN: &[u8] = b"zoda-settlement-batch/v1";

/// A settlement batch prepared for erasure coding.
#[derive(Clone, Debug)]
pub struct SettlementBatch {
    /// Payload: serialized L2 settlement data (blocks, state diffs, proofs…).
    pub payload: Vec<u8>,
}

impl SettlementBatch {
    pub fn new(payload: Vec<u8>) -> Self {
        SettlementBatch { payload }
    }

    /// Stable batch identifier: BLAKE3 over the domain-prefixed payload
    /// (the 16-lane engine when the payload spans multiple chunks).
    pub fn batch_id(&self) -> [u8; 32] {
        let mut buf = Vec::with_capacity(BATCH_DOMAIN.len() + self.payload.len());
        buf.extend_from_slice(BATCH_DOMAIN);
        buf.extend_from_slice(&self.payload);
        blake3_hash(&buf)
    }
}

/// The encoded, distributed form of a settlement batch.
#[derive(Clone, Debug)]
pub struct ShardedBatch {
    pub config: RsConfig,
    /// Original payload length in bytes.
    pub data_len: usize,
    /// `n` shards, each a length-prefixed byte frame (`field::P`-safe bodies
    /// are derived on demand).
    pub shard_bytes: Vec<Vec<u8>>,
    /// Merkle root over all shard digests.
    pub merkle_root: [u8; 32],
    /// Batch identifier.
    pub batch_id: [u8; 32],
}

/// Total number of elements per shard after padding.
fn shard_element_count(data_len: usize, k: usize) -> usize {
    // 30 bits of payload per element: ceil(bits/30) with data_len in BYTES
    let total_elems = (data_len * 8 + 29) / 30;
    let per_shard = (total_elems + k - 1) / k;
    // round up to a multiple of 16 so the 16-lane kernel has no tail
    (per_shard + 15) / 16 * 16
}

/// Pack a byte stream into field elements, 30 bits per element
/// (little-endian bit order).
///
/// **Why 30 and not 31 bits?** The field is `P = 2^31 - 1`; a 31-bit chunk
/// can equal `2^31 - 1 = P`, which is *not* a canonical field element
/// (`P ≡ 0`): erasure arithmetic would silently collapse it to 0 and
/// corrupt the payload. 30-bit chunks are always `< 2^30 < P`, so every
/// stored element is canonical and the RS math is exact.
pub fn pack_bytes_to_field(data: &[u8]) -> Vec<u32> {
    let mut out = Vec::with_capacity(data.len() * 8 / 30 + 2);
    let mut acc: u64 = 0;
    let mut bits: u32 = 0;
    for &b in data {
        acc |= (b as u64) << bits;
        bits += 8;
        while bits >= 30 {
            out.push((acc & 0x3FFF_FFFF) as u32);
            acc >>= 30;
            bits -= 30;
        }
    }
    if bits > 0 {
        out.push((acc & 0x3FFF_FFFF) as u32);
    }
    out
}

/// Unpack field elements produced by [`pack_bytes_to_field`] back into the
/// original byte stream of `len` bytes.
pub fn unpack_field_to_bytes(elems: &[u32], len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len);
    let mut acc: u64 = 0;
    let mut bits: u32 = 0;
    let mut remaining = len;
    for &e in elems {
        acc |= (e as u64) << bits;
        bits += 30;
        while bits >= 8 && remaining > 0 {
            out.push((acc & 0xFF) as u8);
            acc >>= 8;
            bits -= 8;
            remaining -= 1;
        }
        if remaining == 0 {
            break;
        }
    }
    out
}

/// Shard digest for custody/Merkle purposes (includes the shard index so
/// position swaps are caught). BLAKE3 over `(batch_id ‖ index_le ‖ body)`.
pub fn shard_digest(batch_id: &[u8; 32], index: u32, body: &[u8]) -> [u8; 32] {
    let mut buf = Vec::with_capacity(36 + body.len());
    buf.extend_from_slice(batch_id);
    buf.extend_from_slice(&index.to_le_bytes());
    buf.extend_from_slice(body);
    blake3_hash(&buf)
}

/// All `n` shard digests in `ceil(n/16)` vertical passes (the equal-length
/// `hash_x16` batch of the zoda-math BLAKE3 engine — the encode hot path
/// that used to be sha256-bound).
fn shard_digests_x16(batch_id: &[u8; 32], shard_bytes: &[Vec<u8>]) -> Vec<[u8; 32]> {
    let n = shard_bytes.len();
    let mut digests = vec![[0u8; 32]; n];
    let mut start = 0usize;
    while start < n {
        let end = (start + 16).min(n);
        // identical-length digest inputs: 36-byte header + equal shard bodies
        let bufs: Vec<Vec<u8>> = (start..end)
            .map(|i| {
                let mut b = Vec::with_capacity(36 + shard_bytes[i].len());
                b.extend_from_slice(batch_id);
                b.extend_from_slice(&(i as u32).to_le_bytes());
                b.extend_from_slice(&shard_bytes[i]);
                b
            })
            .collect();
        // pad short groups by repeating lane 0 (discarded outputs)
        let refs: [&[u8]; 16] =
            std::array::from_fn(|lane| bufs[lane.min(end - start - 1)].as_slice());
        let outs = hash_x16(refs);
        for (k, i) in (start..end).enumerate() {
            digests[i] = outs[k];
        }
        start = end;
    }
    digests
}

impl ShardedBatch {
    /// RS-encode a settlement batch under `config`.
    pub fn encode(batch: &SettlementBatch, config: RsConfig) -> ShardedBatch {
        let k = config.k;
        let batch_id = batch.batch_id(); // computed exactly once
        let elems = pack_bytes_to_field(&batch.payload);
        let per_shard = shard_element_count(batch.payload.len(), k);
        let mut data_shards: Vec<Vec<u32>> = (0..k)
            .map(|i| {
                let mut s = vec![0u32; per_shard];
                let start = i * per_shard;
                let end = ((i + 1) * per_shard).min(elems.len());
                if start < end {
                    s[..end - start].copy_from_slice(&elems[start..end]);
                }
                s
            })
            .collect();
        // pad total elems up to k * per_shard with zeros (already zeroed)
        let shards = rs_encode(&config, &data_shards);
        data_shards.clear();

        let shard_bytes: Vec<Vec<u8>> = shards
            .iter()
            .map(|s| {
                let mut bytes = Vec::with_capacity(s.len() * 4);
                for &e in s {
                    bytes.extend_from_slice(&e.to_le_bytes());
                }
                bytes
            })
            .collect();

        let digests: Vec<Vec<u8>> = shard_digests_x16(&batch_id, &shard_bytes)
            .into_iter()
            .map(|d| d.to_vec())
            .collect();
        let tree = MerkleTree::build(&digests);
        let root = tree.root().expect("n >= 1 shard");

        ShardedBatch {
            config,
            data_len: batch.payload.len(),
            shard_bytes,
            merkle_root: root,
            batch_id,
        }
    }

    /// Number of shards.
    pub fn shard_count(&self) -> usize {
        self.shard_bytes.len()
    }

    /// Digest of shard `index`.
    pub fn digest_of(&self, index: usize) -> [u8; 32] {
        shard_digest(&self.batch_id, index as u32, &self.shard_bytes[index])
    }

    /// Merkle proof that shard `index` belongs to this batch.
    pub fn proof_of(&self, index: usize) -> Option<MerkleProof> {
        let digests: Vec<Vec<u8>> = (0..self.shard_bytes.len())
            .map(|i| self.digest_of(i).to_vec())
            .collect();
        MerkleTree::build(&digests).proof(index)
    }

    /// Reconstruct the original payload from any `k` shard bodies
    /// `(index, body)` pairs.
    ///
    /// Cryptographic validity of the presented bodies is *not* checked
    /// here — use [`ShardedBatch::verify_shard`] with a Merkle proof (or
    /// custodian attestations) before calling `recover`.
    pub fn recover(&self, present: &[(usize, Vec<u8>)]) -> Option<Vec<u8>> {
        if present.len() < self.config.k {
            return None;
        }
        let mut indices = Vec::with_capacity(self.config.k);
        let mut shard_elems: Vec<Vec<u32>> = Vec::with_capacity(self.config.k);
        let per_shard = self
            .shard_bytes
            .first()
            .map(|b| b.len() / 4)
            .unwrap_or(0);
        for (idx, body) in present.iter().take(self.config.k) {
            indices.push(*idx);
            let mut s = Vec::with_capacity(per_shard);
            for chunk in body.chunks_exact(4) {
                s.push(u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
            }
            shard_elems.push(s);
        }
        let data = rs_decode(&self.config, &indices, &shard_elems)?;
        let mut elems_out: Vec<u32> = Vec::with_capacity(self.config.k * per_shard);
        for shard in &data {
            elems_out.extend_from_slice(shard);
        }
        let bytes = unpack_field_to_bytes(&elems_out, self.data_len);
        if bytes.len() != self.data_len {
            return None;
        }
        Some(bytes)
    }

    /// Verify a custodian's presented shard against the batch's Merkle root.
    pub fn verify_shard(
        &self,
        index: usize,
        body: &[u8],
        proof: &MerkleProof,
    ) -> bool {
        let digest = shard_digest(&self.batch_id, index as u32, body);
        verify_leaf(&self.merkle_root, &digest.to_vec(), proof)
    }
}

/// A custodian node in the DA committee: identity (ML-DSA) + KEM keys.
pub struct Custodian {
    pub identity: NodeIdentity,
    pub keys: CustodianKeys,
}

impl Custodian {
    pub fn generate() -> Self {
        Custodian {
            identity: NodeIdentity::generate(),
            keys: CustodianKeys::generate(),
        }
    }

    /// Open a sealed shard addressed to this custodian.
    pub fn open_sealed(&self, sealed: &SealedMessage, aad: &[u8]) -> Result<Vec<u8>, zoda_stdpq::StdPqError> {
        seal::open(&self.keys.seed, sealed, aad)
    }
}

impl Clone for Custodian {
    /// Rebuild from the private seed material — used by the networked
    /// custodian service to hand per-connection copies of identity + KEM
    /// seed to worker threads.
    fn clone(&self) -> Self {
        Custodian {
            identity: NodeIdentity::from_seed(&self.identity.seed()),
            keys: CustodianKeys::from_seed(&self.keys.seed),
        }
    }
}

/// The full distribution round for one sharded batch:
/// seal every shard to a custodian and collect attestations.
pub struct Distribution {
    /// Sealed shards per custodian (same order as `custodians`).
    pub sealed: Vec<SealedMessage>,
    /// AAD transcript bound into every layer.
    pub aad: Vec<u8>,
}

/// Seal all shards of `batch` to the matching custodian (`custodian i`
/// receives shard `i mod n`), with the batch identity as AAD.
pub fn distribute(batch: &ShardedBatch, custodians: &[Custodian]) -> Option<Distribution> {
    let n = batch.shard_count();
    let mut sealed = Vec::with_capacity(n);
    for i in 0..n {
        let custodian = custodians.get(i % custodians.len())?;
        let mut aad = Vec::with_capacity(40);
        aad.extend_from_slice(&batch.batch_id);
        aad.extend_from_slice(&(i as u32).to_le_bytes());
        aad.extend_from_slice(&batch.merkle_root);
        let s = seal::seal(
            &custodian.keys.encapsulation_key,
            &batch.shard_bytes[i],
            &aad,
        )
        .ok()?;
        sealed.push(s);
    }
    Some(Distribution {
        sealed,
        aad: batch.batch_id.to_vec(),
    })
}

/// Collect the availability certificate set once custodians have attested.
pub fn collect_certificates(
    batch: &ShardedBatch,
    custodians: &[Custodian],
    opened: &[Option<Vec<u8>>],
) -> CertificateSet {
    let mut set = CertificateSet::new();
    for (i, body) in opened.iter().enumerate() {
        if let Some(body) = body {
            let digest = shard_digest(&batch.batch_id, i as u32, body);
            let attestation = CustodyAttestation {
                batch_id: batch.batch_id,
                merkle_root: batch.merkle_root,
                shard_digest: digest,
                shard_index: i as u32,
                k: batch.config.k as u32,
                n: batch.config.n as u32,
            };
            let custodian = &custodians[i % custodians.len()];
            set.push(AvailabilityCertificate::sign(&custodian.identity, attestation));
        }
    }
    set
}

/// Verify a quorum of custody certificates for a batch.
pub fn verify_availability(
    set: &CertificateSet,
    threshold: usize,
) -> Result<QuorumResult, zoda_stdpq::StdPqError> {
    // The per-certificate ML-DSA verifications are independent, so the
    // quorum stage fans out across cores (identical outcomes to the
    // sequential [`CertificateSet::verify_quorum`], fail closed).
    crate::parallel::verify_quorum_parallel(set, threshold, 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_payload(len: usize) -> Vec<u8> {
        let mut x: u64 = 0x1234_5678_9ABC_DEF0;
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
    fn pack_unpack_roundtrip_various_lengths() {
        for len in [0usize, 1, 2, 31, 32, 33, 100, 1000, 4096] {
            let data = test_payload(len);
            let elems = pack_bytes_to_field(&data);
            assert!(elems.iter().all(|&e| e < field::P));
            let back = unpack_field_to_bytes(&elems, len);
            assert_eq!(back, data, "len={}", len);
        }
    }

    #[test]
    fn sharded_batch_roundtrip_with_loss() {
        let payload = test_payload(4096);
        let batch = SettlementBatch::new(payload.clone());
        let cfg = RsConfig::new(4, 8);
        let sharded = ShardedBatch::encode(&batch, cfg);
        assert_eq!(sharded.shard_count(), 8);
        // drop the first 4 (all data shards): recover from parity only
        let present: Vec<(usize, Vec<u8>)> = (4..8)
            .map(|i| (i, sharded.shard_bytes[i].clone()))
            .collect();
        let rec = sharded.recover(&present).unwrap();
        assert_eq!(rec, payload);
    }

    #[test]
    fn any_k_of_n_recovers() {
        let payload = test_payload(977);
        let batch = SettlementBatch::new(payload.clone());
        let sharded = ShardedBatch::encode(&batch, RsConfig::new(6, 12));
        // choose shards 1, 3, 7, 9, 10, 11
        let idx = [1usize, 3, 7, 9, 10, 11];
        let present: Vec<(usize, Vec<u8>)> = idx
            .iter()
            .map(|&i| (i, sharded.shard_bytes[i].clone()))
            .collect();
        assert_eq!(sharded.recover(&present).unwrap(), payload);
    }

    #[test]
    fn merkle_proof_verifies_and_tampered_fails() {
        let payload = test_payload(256);
        let batch = SettlementBatch::new(payload);
        let sharded = ShardedBatch::encode(&batch, RsConfig::new(4, 8));
        let proof = sharded.proof_of(5).unwrap();
        assert!(sharded.verify_shard(5, &sharded.shard_bytes[5], &proof));
        let mut bad = sharded.shard_bytes[5].clone();
        bad[0] ^= 0x01;
        assert!(!sharded.verify_shard(5, &bad, &proof));
    }

    #[test]
    fn end_to_end_custody_pipeline() {
        // encode → seal to custodians → open+attest → quorum → recover
        let payload = test_payload(2048);
        let batch = SettlementBatch::new(payload.clone());
        let cfg = RsConfig::new(4, 8);
        let sharded = ShardedBatch::encode(&batch, cfg);

        let custodians: Vec<Custodian> = (0..8).map(|_| Custodian::generate()).collect();
        let dist = distribute(&sharded, &custodians).unwrap();

        // every custodian opens its shard and attests
        let mut opened: Vec<Option<Vec<u8>>> = Vec::with_capacity(8);
        for i in 0..8 {
            let mut aad = Vec::with_capacity(40);
            aad.extend_from_slice(&sharded.batch_id);
            aad.extend_from_slice(&(i as u32).to_le_bytes());
            aad.extend_from_slice(&sharded.merkle_root);
            let body = seal::open(&custodians[i].keys.seed, &dist.sealed[i], &aad).ok();
            opened.push(body);
        }
        let set = collect_certificates(&sharded, &custodians, &opened);
        assert_eq!(set.len(), 8);
        let quorum = verify_availability(&set, 5).unwrap();
        assert_eq!(quorum.signers, 8);
        assert_eq!(quorum.batch_id, sharded.batch_id);
        assert_eq!(quorum.merkle_root, sharded.merkle_root);

        // reconstruct from shards held by a quorum subset (any k bodies)
        let present: Vec<(usize, Vec<u8>)> = (2..6)
            .map(|i| (i, opened[i].clone().unwrap()))
            .collect();
        assert_eq!(sharded.recover(&present).unwrap(), payload);
    }

    #[test]
    fn empty_payload_survives() {
        let batch = SettlementBatch::new(vec![]);
        let sharded = ShardedBatch::encode(&batch, RsConfig::new(2, 4));
        let present: Vec<(usize, Vec<u8>)> = (0..2)
            .map(|i| (i, sharded.shard_bytes[i].clone()))
            .collect();
        let rec = sharded.recover(&present).unwrap();
        assert!(rec.is_empty());
    }
}

#[cfg(test)]
mod regression_tests {
    use super::*;

    /// Regression: 31-bit packing produced value P (invalid field element)
    /// and silently corrupted payloads containing long 0xFF runs (e.g.
    /// negative i128 settlement fields). The 30-bit packing must keep
    /// every element canonical and every all-ones payload intact.
    #[test]
    fn all_ones_payload_survives_erasure_roundtrip() {
        for len in [31usize, 224, 4096] {
            let payload = vec![0xFFu8; len];
            let elems = pack_bytes_to_field(&payload);
            assert!(
                elems.iter().all(|&e| e < field::P),
                "non-canonical element produced"
            );
            let back = unpack_field_to_bytes(&elems, len);
            assert_eq!(back, payload, "len={}", len);
            // through the erasure layer with all-ones data
            let batch = SettlementBatch::new(payload.clone());
            let sharded = ShardedBatch::encode(&batch, RsConfig::new(4, 8));
            let present: Vec<(usize, Vec<u8>)> = (4..8)
                .map(|i| (i, sharded.shard_bytes[i].clone()))
                .collect();
            assert_eq!(sharded.recover(&present).unwrap(), payload, "len={}", len);
        }
    }

    #[test]
    fn packed_elements_always_below_2p30() {
        // every possible byte pattern must pack to valid elements
        let mut payload = Vec::new();
        let mut x = 0xFDFDE0B28D376F87u64;
        for _ in 0..4096 {
            x ^= x << 13; x ^= x >> 7; x ^= x << 17;
            payload.push((x >> 32) as u8);
            payload.push(x as u8);
        }
        let elems = pack_bytes_to_field(&payload);
        assert!(elems.iter().all(|&e| e < (1 << 30)));
        assert_eq!(unpack_field_to_bytes(&elems, payload.len()), payload);
    }
}
