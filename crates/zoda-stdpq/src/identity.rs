//! ML-DSA-65 node identities (NIST FIPS 204 / `ml-dsa` crate).
//!
//! A custodian's `NodeIdentity` is a long-lived ML-DSA-65 keypair. It signs
//! custody attestations ("I hold shard `i` of batch `X`, digest `Y`"), which
//! aggregate into availability certificates. Signatures are deterministic
//! (FIPS 204 deterministic variant), context-separated via the crate-level
//! domain tag, and serialized as plain byte vectors.

use crate::{domain_sep, os_fill, StdPqError};
use ml_dsa::{MlDsa65, Signature, SigningKey, VerifyingKey};

/// A custodian / validator identity. Wrap `SigningKey<MlDsa65>` with
/// domain-separated signing.
#[derive(Clone)]
pub struct NodeIdentity {
    sk: SigningKey<MlDsa65>,
}

/// Public verifier handle: just the encoded ML-DSA-65 verifying key bytes
/// (1952 bytes).
pub type NodePublicKey = Vec<u8>;

/// Size of an ML-DSA-65 public key in bytes.
pub const ML_DSA_65_PK_LEN: usize = 1952;
/// Size of an ML-DSA-65 detached signature in bytes.
pub const ML_DSA_65_SIG_LEN: usize = 3309;
/// Size of the ML-DSA-65 seed (private key material) in bytes.
pub const ML_DSA_65_SEED_LEN: usize = 32;

impl NodeIdentity {
    /// Generate a fresh identity from the OS RNG.
    pub fn generate() -> Self {
        let mut seed = [0u8; ML_DSA_65_SEED_LEN];
        os_fill(&mut seed);
        Self::from_seed(&seed)
    }

    /// Deterministically derive an identity from a 32-byte seed (for
    /// testing / key derivation hierarchies).
    pub fn from_seed(seed: &[u8; ML_DSA_65_SEED_LEN]) -> Self {
        let sk = SigningKey::<MlDsa65>::from_seed(seed.into());
        NodeIdentity { sk }
    }

    /// The seed: full private-key material (keep secret).
    pub fn seed(&self) -> [u8; ML_DSA_65_SEED_LEN] {
        self.sk.to_seed().into()
    }

    /// Serialized verifying key (safe to publish).
    pub fn public_key(&self) -> NodePublicKey {
        use ml_dsa::Keypair;
        self.sk.verifying_key().encode().to_vec()
    }

    /// Domain-separated detached signature over `payload`.
    pub fn sign(&self, domain: &str, payload: &[u8]) -> Vec<u8> {
        use ml_dsa::Signer;
        let msg = domain_sep(domain, payload);
        let sig: Signature<MlDsa65> = self.sk.sign(&msg);
        sig.encode().to_vec()
    }
}

/// Verify a domain-separated ML-DSA-65 signature.
pub fn verify(
    public_key: &[u8],
    domain: &str,
    payload: &[u8],
    signature: &[u8],
) -> Result<(), StdPqError> {
    use ml_dsa::Verifier;
    if public_key.len() != ML_DSA_65_PK_LEN || signature.len() != ML_DSA_65_SIG_LEN {
        return Err(StdPqError::BadLength);
    }
    let vk =
        VerifyingKey::<MlDsa65>::decode(&public_key.try_into().map_err(|_| StdPqError::BadLength)?);
    let sig = Signature::<MlDsa65>::try_from(&signature[..]).map_err(|_| StdPqError::BadLength)?;
    let msg = domain_sep(domain, payload);
    vk.verify(&msg, &sig).map_err(|_| StdPqError::BadSignature)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sign_verify_roundtrip() {
        let id = NodeIdentity::generate();
        let pk = id.public_key();
        assert_eq!(pk.len(), ML_DSA_65_PK_LEN);
        let sig = id.sign("custody-attest/v1", b"batch 42 shard 7");
        assert_eq!(sig.len(), ML_DSA_65_SIG_LEN);
        assert!(verify(&pk, "custody-attest/v1", b"batch 42 shard 7", &sig).is_ok());
    }

    #[test]
    fn deterministic_from_seed() {
        let seed = [7u8; 32];
        let a = NodeIdentity::from_seed(&seed);
        let b = NodeIdentity::from_seed(&seed);
        assert_eq!(a.public_key(), b.public_key());
        let sa = a.sign("x", b"m");
        assert!(verify(&a.public_key(), "x", b"m", &sa).is_ok());
    }

    #[test]
    fn tampered_payload_rejected() {
        let id = NodeIdentity::generate();
        let sig = id.sign("custody-attest/v1", b"payload");
        assert!(verify(&id.public_key(), "custody-attest/v1", b"payload\x00", &sig).is_err());
    }

    #[test]
    fn tampered_signature_rejected() {
        let id = NodeIdentity::generate();
        let mut sig = id.sign("custody-attest/v1", b"payload");
        sig[10] ^= 0x01;
        assert!(verify(&id.public_key(), "custody-attest/v1", b"payload", &sig).is_err());
    }

    #[test]
    fn wrong_domain_rejected() {
        // The same payload signed under one domain must not verify under another.
        let id = NodeIdentity::generate();
        let sig = id.sign("custody-attest/v1", b"payload");
        assert!(verify(&id.public_key(), "other-domain/v2", b"payload", &sig).is_err());
    }

    #[test]
    fn wrong_key_rejected() {
        let a = NodeIdentity::generate();
        let b = NodeIdentity::generate();
        let sig = a.sign("custody-attest/v1", b"payload");
        assert!(verify(&b.public_key(), "custody-attest/v1", b"payload", &sig).is_err());
    }
}
