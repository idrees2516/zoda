//! Availability certificates: quorum-attested custody of erasure shards.
//!
//! A custodian that receives (and durably stores) shard `i` of settlement
//! batch `B` publishes a signed [`CustodyAttestation`]. Aggregating ≥
//! `threshold` distinct, well-formed attestations for the same
//! `(batch_id, merkle_root)` yields a verifiable *availability proof* that
//! the batch can be reconstructed — without any verifier downloading the
//! batch itself. This is the committee analogue of the tensor-code sampling
//! in `zoda-das`, built entirely on standardized ML-DSA (FIPS 204).

use crate::identity::{verify as verify_identity, NodeIdentity};
use crate::StdPqError;

/// Everything the custodian attests to: fixed-size, canonical little-endian
/// encoding, so signatures are unambiguous.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CustodyAttestation {
    /// 32-byte identifier of the settlement batch (e.g. SHA-256 of the batch header).
    pub batch_id: [u8; 32],
    /// 32-byte Merkle root over all shards of the batch.
    pub merkle_root: [u8; 32],
    /// 32-byte digest of the individual shard being held.
    pub shard_digest: [u8; 32],
    /// Index of the shard within the erasure-coded set.
    pub shard_index: u32,
    /// Number of data shards (k of (k, n) erasure code).
    pub k: u32,
    /// Total number of shards (n of (k, n) erasure code).
    pub n: u32,
}

impl CustodyAttestation {
    /// Canonical byte encoding: three 32-byte ids, then little-endian u32
    /// fields (112 bytes total).
    pub fn to_bytes(&self) -> [u8; 112] {
        let mut out = [0u8; 112];
        out[..32].copy_from_slice(&self.batch_id);
        out[32..64].copy_from_slice(&self.merkle_root);
        out[64..96].copy_from_slice(&self.shard_digest);
        let mut o = 96;
        out[o..o + 4].copy_from_slice(&self.shard_index.to_le_bytes());
        o += 4;
        out[o..o + 4].copy_from_slice(&self.k.to_le_bytes());
        o += 4;
        out[o..o + 4].copy_from_slice(&self.n.to_le_bytes());
        out
    }
}

/// Domain tag for custody attestations.
pub const CUSTODY_DOMAIN: &str = "custody-attest/v1";

/// A single custodian's signed availability certificate.
#[derive(Clone, Debug, PartialEq)]
pub struct AvailabilityCertificate {
    /// What is attested.
    pub attestation: CustodyAttestation,
    /// Serialized ML-DSA-65 verifying key of the custodian.
    pub custodian_pk: Vec<u8>,
    /// ML-DSA-65 detached signature over `CUSTODY_DOMAIN || attestation`.
    pub signature: Vec<u8>,
}

impl AvailabilityCertificate {
    /// Have `identity` sign an attestation.
    pub fn sign(identity: &NodeIdentity, attestation: CustodyAttestation) -> Self {
        let signature = identity.sign(CUSTODY_DOMAIN, &attestation.to_bytes());
        AvailabilityCertificate {
            attestation,
            custodian_pk: identity.public_key(),
            signature,
        }
    }

    /// Check the signature and canonical form.
    pub fn verify(&self) -> Result<(), StdPqError> {
        verify_identity(
            &self.custodian_pk,
            CUSTODY_DOMAIN,
            &self.attestation.to_bytes(),
            &self.signature,
        )
    }
}

/// An aggregation of certificates with quorum checking.
#[derive(Clone, Debug, Default)]
pub struct CertificateSet {
    certs: Vec<AvailabilityCertificate>,
}

impl CertificateSet {
    pub fn new() -> Self {
        CertificateSet { certs: Vec::new() }
    }

    pub fn push(&mut self, cert: AvailabilityCertificate) {
        self.certs.push(cert);
    }

    pub fn len(&self) -> usize {
        self.certs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.certs.is_empty()
    }

    pub fn certificates(&self) -> &[AvailabilityCertificate] {
        &self.certs
    }

    /// Verify every certificate and count **distinct** custodians that
    /// attest to the same `(batch_id, merkle_root)`. Succeeds when at
    /// least `threshold` distinct valid custodians agree.
    pub fn verify_quorum(&self, threshold: usize) -> Result<QuorumResult, StdPqError> {
        let mut distinct: Vec<(Vec<u8>, CustodyAttestation)> = Vec::new();
        let mut valid = 0usize;
        let mut invalid = 0usize;
        for cert in &self.certs {
            if cert.verify().is_err() {
                invalid += 1;
                continue;
            }
            valid += 1;
            match distinct.iter().position(|(pk, _)| *pk == cert.custodian_pk) {
                Some(i) => {
                    // same custodian must not flip-flop between batches
                    if distinct[i].1.batch_id != cert.attestation.batch_id
                        || distinct[i].1.merkle_root != cert.attestation.merkle_root
                    {
                        return Err(StdPqError::BadSignature);
                    }
                    // duplicate certificate for the same batch: shard may differ, keep first
                }
                None => distinct.push((
                    cert.custodian_pk.clone(),
                    cert.attestation.clone(),
                )),
            }
        }
        if distinct.len() >= threshold {
            Ok(QuorumResult {
                signers: distinct.len(),
                valid_certificates: valid,
                invalid_certificates: invalid,
                batch_id: distinct[0].1.batch_id,
                merkle_root: distinct[0].1.merkle_root,
            })
        } else {
            Err(StdPqError::BadSignature)
        }
    }
}

/// Result of a successful quorum verification.
#[derive(Clone, Debug, PartialEq)]
pub struct QuorumResult {
    /// Number of distinct valid custodians.
    pub signers: usize,
    /// Total certificates that verified.
    pub valid_certificates: usize,
    /// Certificates that failed verification (evidence of faults).
    pub invalid_certificates: usize,
    /// The batch the quorum agreed on.
    pub batch_id: [u8; 32],
    /// The Merkle root the quorum agreed on.
    pub merkle_root: [u8; 32],
}

#[cfg(test)]
mod tests {
    use super::*;

    fn attestation(shard: u32) -> CustodyAttestation {
        CustodyAttestation {
            batch_id: [0xAB; 32],
            merkle_root: [0xCD; 32],
            shard_digest: [shard as u8; 32],
            shard_index: shard,
            k: 16,
            n: 32,
        }
    }

    #[test]
    fn certificate_roundtrip() {
        let id = NodeIdentity::generate();
        let cert = AvailabilityCertificate::sign(&id, attestation(7));
        assert!(cert.verify().is_ok());
    }

    #[test]
    fn tampered_attestation_rejected() {
        let id = NodeIdentity::generate();
        let mut cert = AvailabilityCertificate::sign(&id, attestation(7));
        cert.attestation.shard_index = 8;
        assert!(cert.verify().is_err());
    }

    #[test]
    fn quorum_counts_distinct_custodians() {
        let mut set = CertificateSet::new();
        // certificates from 5 distinct custodians
        for i in 0..5 {
            let id = NodeIdentity::generate();
            set.push(AvailabilityCertificate::sign(&id, attestation(i)));
        }
        let r = set.verify_quorum(5).unwrap();
        assert_eq!(r.signers, 5);
        assert_eq!(r.valid_certificates, 5);
    }

    #[test]
    fn quorum_below_threshold_fails() {
        let mut set = CertificateSet::new();
        for i in 0..2 {
            let id = NodeIdentity::generate();
            set.push(AvailabilityCertificate::sign(&id, attestation(i)));
        }
        assert!(set.verify_quorum(3).is_err());
    }

    #[test]
    fn duplicate_signer_does_not_inflate_quorum() {
        let id = NodeIdentity::generate();
        let mut set = CertificateSet::new();
        set.push(AvailabilityCertificate::sign(&id, attestation(1)));
        set.push(AvailabilityCertificate::sign(&id, attestation(2)));
        set.push(AvailabilityCertificate::sign(&id, attestation(3)));
        // same signer, 3 certs: distinct = 1
        assert!(set.verify_quorum(2).is_err());
        assert!(set.verify_quorum(1).is_ok());
    }

    #[test]
    fn conflicting_batches_rejected() {
        let id = NodeIdentity::generate();
        let mut set = CertificateSet::new();
        set.push(AvailabilityCertificate::sign(&id, attestation(1)));
        let mut other = attestation(2);
        other.batch_id = [0x11; 32];
        set.push(AvailabilityCertificate::sign(&id, other));
        assert!(set.verify_quorum(1).is_err());
    }

    #[test]
    fn invalid_certificates_are_reported_not_fatal() {
        let mut set = CertificateSet::new();
        let id = NodeIdentity::generate();
        set.push(AvailabilityCertificate::sign(&id, attestation(1)));
        let mut bad = AvailabilityCertificate::sign(&id, attestation(2));
        bad.signature[0] ^= 0xFF; // corrupt
        set.push(bad);
        let r = set.verify_quorum(1).unwrap();
        assert_eq!(r.invalid_certificates, 1);
        assert_eq!(r.signers, 1);
    }
}
