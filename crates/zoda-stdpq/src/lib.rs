//! # zoda-stdpq — standardized post-quantum security layer for the zoda DA stack
//!
//! **Hard rule, enforced by dependency choice rather than convention: no
//! hand-rolled cryptography in the identity / transport layer.** Every
//! primitive below is a standardized, widely-audited RustCrypto
//! implementation:
//!
//! | Role | Algorithm | Standard | Crate |
//! |------|-----------|----------|-------|
//! | Key encapsulation | ML-KEM-768 | NIST FIPS 203 | `ml-kem` 0.3 |
//! | Node / committee signatures | ML-DSA-65 | NIST FIPS 204 | `ml-dsa` 0.1 |
//! | Long-term hash-based signatures | SLH-DSA-SHA2-128s | NIST FIPS 205 | `slh-dsa` 0.2 |
//! | AEAD (symmetric) | ChaCha20-Poly1305 | RFC 8439 | `chacha20poly1305` 0.11 |
//! | KDF / digests | SHA3 / SHAKE256 | FIPS 202 | `sha3` 0.10 |
//!
//! The lattice polynomial *commitment* in `zoda-pq` is orthogonal: it is a
//! commitment scheme (research primitive used for hiding/binding polynomial
//! openings) and is never used for channel security or authentication here.
//!
//! ## Role of each primitive in the DA pipeline
//!
//! - [`identity::NodeIdentity`] (ML-DSA-65) — custodian identities; signs
//!   [`cert::CustodyAttestation`]s that a shard is being held, producing an
//!   [`cert::AvailabilityCertificate`]. Quorum of these = availability proof
//!   without downloading the data.
//! - [`seal::SealedMessage`] (ML-KEM-768 + ChaCha20-Poly1305) — KEM-DEM
//!   construction: encrypt shard payloads to a custodian's encapsulation key.
//!   32-byte shared secret → SHAKE256 KDF → RFC 8439 AEAD.
//! - [`hashsign::AnchorSigner`] (SLH-DSA-128s) — stateful-hash-based
//!   signatures for long-lived settlement anchors; the conservative
//!   "smallest attack surface" option for artifacts that must stay
//!   verifiable for decades, and the stepping stone to the project's
//!   hash-based-signature roadmap.
//!
//! ## Domain separation
//!
//! Every signature and KDF in this crate binds the fixed context string
//! [`ZODA_DA_DOMAIN`] plus a per-use domain tag (e.g. `"custody-attest/v1"`),
//! so a key used for one purpose can never be replayed against another.

pub mod cert;
pub mod hashsign;
pub mod identity;
pub mod seal;

/// Fixed domain-separation prefix bound into every signed/derived artefact.
pub const ZODA_DA_DOMAIN: &str = "zoda/da/v1";

/// Errors from the standardized-PQ layer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StdPqError {
    /// Byte slice had the wrong length for the target key/signature type.
    BadLength,
    /// AEAD authentication failed (ciphertext tampered or wrong key).
    Authentication,
    /// Signature verification failed.
    BadSignature,
}

impl std::fmt::Display for StdPqError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            StdPqError::BadLength => write!(f, "bad byte length for PQ primitive"),
            StdPqError::Authentication => write!(f, "AEAD authentication failed"),
            StdPqError::BadSignature => write!(f, "signature verification failed"),
        }
    }
}

impl std::error::Error for StdPqError {}

/// Fill `buf` from the operating-system RNG (`getrandom::SysRng`).
pub fn os_fill(buf: &mut [u8]) {
    getrandom::fill(buf).expect("OS RNG unavailable");
}

/// Build a domain-separated message: `ZODA_DA_DOMAIN || ":" || domain || ":" || payload`.
fn domain_sep(domain: &str, payload: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(ZODA_DA_DOMAIN.len() + domain.len() + payload.len() + 2);
    out.extend_from_slice(ZODA_DA_DOMAIN.as_bytes());
    out.push(b':');
    out.extend_from_slice(domain.as_bytes());
    out.push(b':');
    out.extend_from_slice(payload);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn domain_separator_is_stable_and_injective() {
        let a = domain_sep("a", b"payload");
        let b = domain_sep("ab", b"ayload");
        assert_ne!(a, b);
        assert!(a.starts_with(ZODA_DA_DOMAIN.as_bytes()));
        assert!(a.ends_with(b"payload"));
    }
}
