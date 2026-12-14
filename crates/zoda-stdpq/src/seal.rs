//! KEM-DEM sealing: ML-KEM-768 (FIPS 203) + ChaCha20-Poly1305 (RFC 8439).
//!
//! `SealedMessage` encrypts a shard payload to a custodian's encapsulation
//! key in a single self-contained envelope:
//!
//! 1. ML-KEM-768 encapsulation produces a 32-byte shared secret `ss` and a
//!    1088-byte ciphertext;
//! 2. `ss` and the AAD transcript are run through SHAKE256 (`FIPS 202`) with
//!    a fixed domain label to derive the 32-byte AEAD key;
//! 3. the payload is sealed with ChaCha20-Poly1305 under a fresh 96-bit
//!    nonce, with the caller's associated data bound as AAD.
//!
//! Decapsulation failure implicitly derails the KDF, and the AEAD tag
//! protects both payload and AAD: no plaintext is ever released unless every
//! layer verifies.

use crate::{os_fill, StdPqError, ZODA_DA_DOMAIN};
use chacha20poly1305::aead::{Aead, KeyInit, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use ml_kem::kem::{Decapsulate, Encapsulate, Key as KemKey, KeyExport};
use ml_kem::{MlKem768, Seed as KemSeed};
use rand_core::UnwrapErr;
use sha3::digest::{ExtendableOutput, Update, XofReader};
use sha3::Shake256;

/// The infallible OS RNG handle accepted by the RustCrypto PQ crates.
fn os_rng() -> UnwrapErr<getrandom::SysRng> {
    UnwrapErr(getrandom::SysRng)
}

/// ML-KEM-768 encapsulation-ciphertext length in bytes.
pub const ML_KEM_768_CT_LEN: usize = 1088;
/// ML-KEM-768 encapsulation-key (public) length in bytes.
pub const ML_KEM_768_EK_LEN: usize = 1184;
/// ML-KEM-768 seed (decapsulation key) length in bytes.
pub const ML_KEM_768_SEED_LEN: usize = 64;
/// ChaCha20-Poly1305 nonce length.
pub const CHACHA_NONCE_LEN: usize = 12;
/// ChaCha20-Poly1305 key length.
pub const CHACHA_KEY_LEN: usize = 32;

/// A custodian's keypair for receiving sealed shards.
#[derive(Clone)]
pub struct CustodianKeys {
    /// ML-KEM-768 seed — the decapsulation key (64 bytes, private).
    pub seed: [u8; ML_KEM_768_SEED_LEN],
    /// Encoded encapsulation key (1184 bytes, public).
    pub encapsulation_key: Vec<u8>,
}

impl CustodianKeys {
    /// Fresh keypair from the OS RNG.
    pub fn generate() -> Self {
        use ml_kem::kem::Kem;
        let (dk, ek) = MlKem768::generate_keypair_from_rng(&mut os_rng());
        let seed: [u8; ML_KEM_768_SEED_LEN] = dk.to_bytes().into();
        let ek_bytes: [u8; ML_KEM_768_EK_LEN] = ek.to_bytes().into();
        CustodianKeys {
            seed,
            encapsulation_key: ek_bytes.to_vec(),
        }
    }

    /// Rebuild from a stored seed.
    pub fn from_seed(seed: &[u8; ML_KEM_768_SEED_LEN]) -> Self {
        let dk = ml_kem::DecapsulationKey::<MlKem768>::from_seed(KemSeed::try_from(&seed[..]).unwrap());
        let ek = decapsulation_to_ek(&dk);
        CustodianKeys {
            seed: *seed,
            encapsulation_key: ek,
        }
    }
}

/// Recover the encapsulation key bytes from a decapsulation key seed.
fn decapsulation_to_ek(dk: &ml_kem::DecapsulationKey<MlKem768>) -> Vec<u8> {
    // ML-KEM-768: derive the re-encoded encapsulation key.
    let ek = dk.encapsulation_key();
    ek.to_bytes().to_vec()
}

/// A sealed (encrypted) shard envelope.
#[derive(Clone, Debug, PartialEq)]
pub struct SealedMessage {
    /// ML-KEM-768 encapsulation ciphertext (1088 bytes).
    pub kem_ct: Vec<u8>,
    /// RFC 8439 96-bit nonce.
    pub nonce: [u8; CHACHA_NONCE_LEN],
    /// ChaCha20-Poly1305 ciphertext + 16-byte tag.
    pub ciphertext: Vec<u8>,
}

/// KDF: SHAKE256(shared_secret || domain || aad) → 32-byte ChaCha key.
fn kdf(ss: &[u8], aad: &[u8]) -> [u8; CHACHA_KEY_LEN] {
    let mut xof = Shake256::default();
    xof.update(ss);
    xof.update(ZODA_DA_DOMAIN.as_bytes());
    xof.update(b"chacha20poly1305-key");
    xof.update(aad);
    let mut key = [0u8; CHACHA_KEY_LEN];
    let mut reader = xof.finalize_xof();
    reader.read(&mut key);
    key
}

/// Seal `plaintext` to the custodian behind `encapsulation_key_bytes`,
/// binding `aad` into both the KDF and the AEAD.
pub fn seal(
    encapsulation_key_bytes: &[u8],
    plaintext: &[u8],
    aad: &[u8],
) -> Result<SealedMessage, StdPqError> {
    if encapsulation_key_bytes.len() != ML_KEM_768_EK_LEN {
        return Err(StdPqError::BadLength);
    }
    let ek_arr: KemKey<ml_kem::EncapsulationKey<MlKem768>> =
        encapsulation_key_bytes
            .try_into()
            .map_err(|_| StdPqError::BadLength)?;
    let ek = ml_kem::EncapsulationKey::<MlKem768>::new(&ek_arr)
        .map_err(|_| StdPqError::BadLength)?;
    let (kem_ct, ss) = ek.encapsulate_with_rng(&mut os_rng());

    let key = kdf(ss.as_slice(), aad);
    let cipher = ChaCha20Poly1305::new_from_slice(&key).expect("32-byte key");
    let mut nonce = [0u8; CHACHA_NONCE_LEN];
    os_fill(&mut nonce);
    let nonce_arr: Nonce = nonce.into();
    let ciphertext = cipher
        .encrypt(&nonce_arr, Payload {
            msg: plaintext,
            aad,
        })
        .map_err(|_| StdPqError::Authentication)?;
    Ok(SealedMessage {
        kem_ct: kem_ct.to_vec(),
        nonce,
        ciphertext,
    })
}

/// Open a [`SealedMessage`] with a custodian's decapsulation seed.
/// `aad` must be identical to the sealing call.
pub fn open(
    seed: &[u8; ML_KEM_768_SEED_LEN],
    sealed: &SealedMessage,
    aad: &[u8],
) -> Result<Vec<u8>, StdPqError> {
    if sealed.kem_ct.len() != ML_KEM_768_CT_LEN {
        return Err(StdPqError::BadLength);
    }
    let dk = ml_kem::DecapsulationKey::<MlKem768>::from_seed(
        KemSeed::try_from(&seed[..]).map_err(|_| StdPqError::BadLength)?,
    );
    let kem_ct = ml_kem::kem::Ciphertext::<MlKem768>::try_from(&sealed.kem_ct[..])
        .map_err(|_| StdPqError::BadLength)?;
    let ss = dk.decapsulate(&kem_ct);
    let key = kdf(ss.as_slice(), aad);
    let cipher = ChaCha20Poly1305::new_from_slice(&key).expect("32-byte key");
    let nonce_arr: Nonce = sealed.nonce.into();
    cipher
        .decrypt(
            &nonce_arr,
            Payload {
                msg: &sealed.ciphertext,
                aad,
            },
        )
        .map_err(|_| StdPqError::Authentication)
}

#[cfg(test)]
mod tests {
    use super::*;

    const AAD: &[u8] = b"batch=42;shard=7";

    #[test]
    fn seal_open_roundtrip() {
        let custodian = CustodianKeys::generate();
        let plaintext = b"shard payload: 0xdeadbeef".to_vec();
        let sealed = seal(&custodian.encapsulation_key, &plaintext, AAD).unwrap();
        assert_eq!(sealed.kem_ct.len(), ML_KEM_768_CT_LEN);
        let recovered = open(&custodian.seed, &sealed, AAD).unwrap();
        assert_eq!(recovered, plaintext);
    }

    #[test]
    fn from_seed_reproduces_keypair() {
        let mut seed = [0u8; ML_KEM_768_SEED_LEN];
        os_fill(&mut seed);
        let a = CustodianKeys::from_seed(&seed);
        assert_eq!(a.encapsulation_key.len(), ML_KEM_768_EK_LEN);
        let b = CustodianKeys::from_seed(&seed);
        assert_eq!(a.encapsulation_key, b.encapsulation_key);
    }

    #[test]
    fn tampered_ciphertext_fails() {
        let custodian = CustodianKeys::generate();
        let mut sealed = seal(&custodian.encapsulation_key, b"secret", AAD).unwrap();
        sealed.ciphertext[0] ^= 0x01;
        assert_eq!(
            open(&custodian.seed, &sealed, AAD).err(),
            Some(StdPqError::Authentication)
        );
    }

    #[test]
    fn wrong_aad_fails() {
        let custodian = CustodianKeys::generate();
        let sealed = seal(&custodian.encapsulation_key, b"secret", AAD).unwrap();
        assert_eq!(
            open(&custodian.seed, &sealed, b"batch=42;shard=8").err(),
            Some(StdPqError::Authentication)
        );
    }

    #[test]
    fn wrong_recipient_fails() {
        let a = CustodianKeys::generate();
        let b = CustodianKeys::generate();
        let sealed = seal(&a.encapsulation_key, b"secret", AAD).unwrap();
        assert!(open(&b.seed, &sealed, AAD).is_err());
    }

    #[test]
    fn tampered_kem_ct_fails() {
        let custodian = CustodianKeys::generate();
        let mut sealed = seal(&custodian.encapsulation_key, b"secret", AAD).unwrap();
        sealed.kem_ct[5] ^= 0x01;
        // A modified KEM ciphertext decapsulates to a *different* shared
        // secret (implicit rejection), so the AEAD key derivation diverges
        // and authentication must fail.
        assert_eq!(
            open(&custodian.seed, &sealed, AAD).err(),
            Some(StdPqError::Authentication)
        );
    }

    #[test]
    fn fresh_nonce_per_message() {
        let custodian = CustodianKeys::generate();
        let a = seal(&custodian.encapsulation_key, b"x", AAD).unwrap();
        let b = seal(&custodian.encapsulation_key, b"x", AAD).unwrap();
        assert_ne!(a.nonce, b.nonce);
        assert_ne!(a.kem_ct, b.kem_ct);
    }
}
