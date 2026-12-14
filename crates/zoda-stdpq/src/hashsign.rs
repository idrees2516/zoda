//! SLH-DSA (SPHINCS+) settlement anchors (NIST FIPS 205 / `slh-dsa` crate).
//!
//! SLH-DSA is a *stateless* hash-based signature scheme: its security rests
//! only on hash-function preimage/resistance properties, with no number
//! theory that a quantum computer can attack. That makes it the
//! conservative choice for artifacts that must remain verifiable for
//! decades — settlement roots anchored on L1, and the migration path toward
//! the project's wider hash-based-signature roadmap.
//!
//! We use the small/fast **SLH-DSA-SHA2-128s** parameter set: ~7.8 KB
//! signatures, ~few-ms signing — perfectly adequate for one anchor per
//! settlement interval (the hot path stays on ML-DSA-65).

use crate::{domain_sep, StdPqError};
use slh_dsa::{Sha2_128s, Signature, SigningKey, VerifyingKey};

/// A long-term anchor signer (SLH-DSA-SHA2-128s).
#[derive(Clone)]
pub struct AnchorSigner {
    sk: SigningKey<Sha2_128s>,
}

/// Serialized verifying key for an anchor (32 bytes).
pub type AnchorPublicKey = Vec<u8>;

impl AnchorSigner {
    /// Generate from the OS RNG.
    pub fn generate() -> Self {
        AnchorSigner {
            sk: SigningKey::new(&mut rand_core::UnwrapErr(getrandom::SysRng)),
        }
    }

    /// Rebuild from serialized key material.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, StdPqError> {
        Ok(AnchorSigner {
            sk: SigningKey::<Sha2_128s>::try_from(bytes).map_err(|_| StdPqError::BadLength)?,
        })
    }

    /// Serialized signing key.
    pub fn to_bytes(&self) -> Vec<u8> {
        self.sk.to_bytes().to_vec()
    }

    /// Serialized verifying key (32 bytes — safe to publish).
    pub fn public_key(&self) -> AnchorPublicKey {
        use slh_dsa::signature::Keypair;
        let vk = self.sk.verifying_key();
        let bytes = vk.to_bytes();
        bytes.to_vec()
    }

    /// Domain-separated detached signature (deterministic).
    pub fn sign(&self, domain: &str, payload: &[u8]) -> Vec<u8> {
        use slh_dsa::signature::Signer;
        let msg = domain_sep(domain, payload);
        let sig: Signature<Sha2_128s> = self.sk.sign(&msg);
        sig.to_vec()
    }
}

/// Verify a domain-separated SLH-DSA signature against a serialized
/// verifying key.
pub fn verify(
    public_key: &[u8],
    domain: &str,
    payload: &[u8],
    signature: &[u8],
) -> Result<(), StdPqError> {
    use slh_dsa::signature::Verifier;
    let vk = VerifyingKey::<Sha2_128s>::try_from(public_key).map_err(|_| StdPqError::BadLength)?;
    let sig = Signature::<Sha2_128s>::try_from(signature).map_err(|_| StdPqError::BadLength)?;
    let msg = domain_sep(domain, payload);
    vk.verify(&msg, &sig).map_err(|_| StdPqError::BadSignature)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sign_verify_roundtrip() {
        let signer = AnchorSigner::generate();
        let pk = signer.public_key();
        assert_eq!(pk.len(), 32);
        let sig = signer.sign("settlement-anchor/v1", b"root hash goes here");
        assert!(!sig.is_empty());
        assert!(verify(&pk, "settlement-anchor/v1", b"root hash goes here", &sig).is_ok());
    }

    #[test]
    fn key_serialization_roundtrip() {
        let signer = AnchorSigner::generate();
        let bytes = signer.to_bytes();
        let restored = AnchorSigner::from_bytes(&bytes).unwrap();
        assert_eq!(restored.public_key(), signer.public_key());
        let sig = restored.sign("settlement-anchor/v1", b"m");
        assert!(verify(&signer.public_key(), "settlement-anchor/v1", b"m", &sig).is_ok());
    }

    #[test]
    fn tampering_rejected() {
        let signer = AnchorSigner::generate();
        let pk = signer.public_key();
        let mut sig = signer.sign("settlement-anchor/v1", b"root");
        sig[10] ^= 0x01;
        assert!(verify(&pk, "settlement-anchor/v1", b"root", &sig).is_err());
        assert!(verify(&pk, "settlement-anchor/v1", b"roOt", &signer.sign("settlement-anchor/v1", b"root")).is_err());
    }
}
