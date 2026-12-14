//! WOTS+C core: stateful hash chains over keyed BLAKE3.
//!
//! Ported from the `perp-options-clob/pq-sig` reference (itself from
//! commonwarexyz/monorepo PR #6086) with zoda domain strings. All
//! buffers are fixed-size; everything is deterministic.

/// Number of Winternitz hash chains per signature.
pub const CHAINS: usize = 16;

/// Maximum position (step hashes) along each chain (`0..=255`).
pub const STEPS: u8 = 255;

/// Asymmetric WOTS+C target sum across the 16 message-digest bytes.
///
/// Above the midpoint (16 × 255/2 = 2,040) this shifts work to the
/// signer: the verifier walks `16 × 255 − 2,585 = 1,495` step hashes per
/// signature (−27%) at unchanged 2^-128 forgery security.
pub const TARGET_SUM: u32 = 2_585;

/// Truncated hash width in bytes (128-bit security).
pub const DIGEST_LEN: usize = 16;

/// Encoded signature size: 16 chains × 16 B + 16 B salt = 272 B.
pub const SIG_SIZE: usize = CHAINS * DIGEST_LEN + DIGEST_LEN;

/// Steady-state auth size: 16 B next-key-hash + 272 B signature = 288 B.
pub const AUTH_SIZE: usize = DIGEST_LEN + SIG_SIZE;

const MSG_INPUT_LEN: usize = 16 + 8 + 16 + 16 + 32; // 88 B
const PK_INPUT_LEN: usize = 16 + 8 + CHAINS * DIGEST_LEN; // 280 B
const MASTER_DOMAIN: &[u8] = b"_ZODA_WOTS_MASTER_V1";
const LABEL_DOMAIN: &[u8] = b"_ZODA_WOTS_LABEL_V1";
const SALT_DOMAIN: &[u8] = b"_ZODA_WOTS_SALT_V1";

/// Byte-sum of the first 16 digest bytes.
#[inline]
fn digit_sum(bytes: &[u8; DIGEST_LEN]) -> u32 {
    let mut sum = 0_u32;
    for &b in bytes {
        sum += u32::from(b);
    }
    sum
}

/// The 64-byte zero-prefix compression block for one chain step:
/// `[0u8; 44] || val[16] || pos_le_u32`.
#[inline]
fn step_block(val: &[u8; DIGEST_LEN], pos: u32) -> [u8; 64] {
    let mut block = [0_u8; 64];
    block[44..60].copy_from_slice(val);
    block[60..64].copy_from_slice(&pos.to_le_bytes());
    block
}

/// Per-chain 32-byte key: `BLAKE3(label || counter_le || chain_index)`.
///
/// Keys are derived fresh for every (label, counter) pair, so chain
/// values from different counters never mix domains.
fn chain_key(label: &[u8; DIGEST_LEN], counter: u64, chain: u8) -> [u8; 32] {
    let mut buf = [0_u8; 25];
    buf[..16].copy_from_slice(label);
    buf[16..24].copy_from_slice(&counter.to_le_bytes());
    buf[24] = chain;
    *blake3::hash(&buf).as_bytes()
}

/// Secret chain start for chain `i` at `counter`:
/// `BLAKE3(master_seed || counter_le || chain_index)[..16]`.
fn chain_start(master_seed: &[u8; 32], counter: u64, chain: u8) -> [u8; DIGEST_LEN] {
    let mut buf = [0_u8; 41];
    buf[..32].copy_from_slice(master_seed);
    buf[32..40].copy_from_slice(&counter.to_le_bytes());
    buf[40] = chain;
    blake3::hash(&buf).as_bytes()[..DIGEST_LEN]
        .try_into()
        .unwrap_or([0; DIGEST_LEN])
}

/// Walk `steps` chain steps from `val` at position `pos`.
///
/// Each step is one keyed BLAKE3 compression of the zero-prefix 64-byte
/// block — the operation the blake3 crate vectorizes 16-wide on
/// AVX-512.
#[inline]
fn walk(key: &[u8; 32], val: &[u8; DIGEST_LEN], pos: u32, steps: usize) -> [u8; DIGEST_LEN] {
    let mut cur = *val;
    let mut p = pos;
    for _ in 0..steps {
        let block = step_block(&cur, p);
        cur = blake3::keyed_hash(key, &block).as_bytes()[..DIGEST_LEN]
            .try_into()
            .unwrap_or([0; DIGEST_LEN]);
        p = p.wrapping_add(1);
    }
    cur
}

/// Key hash `K_c`: `BLAKE3(label || counter_le || chain_ends)[..16]`
/// where `chain_ends` are the 16 chain values after 255 steps — the
/// public key state of the account at counter `c`.
fn key_hash(master_seed: &[u8; 32], label: &[u8; DIGEST_LEN], counter: u64) -> [u8; DIGEST_LEN] {
    let mut pk_input = [0_u8; PK_INPUT_LEN];
    pk_input[..16].copy_from_slice(label);
    pk_input[16..24].copy_from_slice(&counter.to_le_bytes());
    for i in 0..CHAINS {
        let key = chain_key(label, counter, i as u8);
        let start = chain_start(master_seed, counter, i as u8);
        let end = walk(&key, &start, 0, usize::from(STEPS));
        pk_input[24 + i * DIGEST_LEN..24 + (i + 1) * DIGEST_LEN].copy_from_slice(&end);
    }
    blake3::hash(&pk_input).as_bytes()[..DIGEST_LEN]
        .try_into()
        .unwrap_or([0; DIGEST_LEN])
}

/// Message-digest input: `label || counter_le || salt || next_key_hash || msg`.
#[inline]
fn msg_input(
    label: &[u8; DIGEST_LEN],
    counter: u64,
    salt: &[u8; DIGEST_LEN],
    next_key_hash: &[u8; DIGEST_LEN],
    msg: &[u8; 32],
) -> [u8; MSG_INPUT_LEN] {
    let mut buf = [0_u8; MSG_INPUT_LEN];
    buf[..16].copy_from_slice(label);
    buf[16..24].copy_from_slice(&counter.to_le_bytes());
    buf[24..40].copy_from_slice(salt);
    buf[40..56].copy_from_slice(next_key_hash);
    buf[56..].copy_from_slice(msg);
    buf
}

/// The 272-byte WOTS+C signature: 16 chain values at positions
/// `d_0..d_15` plus the 16-byte grinding salt.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HashChainSig {
    /// Intermediate chain values: chain `i` is revealed at position
    /// `d_i` (the i-th byte of the ground message digest).
    pub chains: [[u8; DIGEST_LEN]; CHAINS],
    /// The grinding salt achieving `digit_sum == TARGET_SUM`.
    pub salt: [u8; DIGEST_LEN],
}

impl HashChainSig {
    /// Encode into the 272-byte wire form.
    #[must_use]
    pub fn to_bytes(&self) -> [u8; SIG_SIZE] {
        let mut out = [0_u8; SIG_SIZE];
        for (i, chain) in self.chains.iter().enumerate() {
            out[i * DIGEST_LEN..(i + 1) * DIGEST_LEN].copy_from_slice(chain);
        }
        out[CHAINS * DIGEST_LEN..].copy_from_slice(&self.salt);
        out
    }

    /// Decode from the 272-byte wire form.
    ///
    /// # Errors
    /// Returns `None` when the slice is not exactly [`SIG_SIZE`] long.
    pub fn from_bytes(bytes: &[u8]) -> Option<Self> {
        if bytes.len() != SIG_SIZE {
            return None;
        }
        let mut chains = [[0_u8; DIGEST_LEN]; CHAINS];
        for (i, chain) in chains.iter_mut().enumerate() {
            chain.copy_from_slice(&bytes[i * DIGEST_LEN..(i + 1) * DIGEST_LEN]);
        }
        let mut salt = [0_u8; DIGEST_LEN];
        salt.copy_from_slice(&bytes[CHAINS * DIGEST_LEN..]);
        Some(Self { chains, salt })
    }
}

/// The 288-byte steady-state auth payload attached to a message:
/// `next_key_hash || sig`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HashChainAuth {
    /// The committed public key state for the *next* counter (`K_{c+1}`).
    pub next_key_hash: [u8; DIGEST_LEN],
    /// The 272-byte WOTS+C signature over the message at counter `c`.
    pub sig: HashChainSig,
}

impl HashChainAuth {
    /// Encode into the 288-byte wire form.
    #[must_use]
    pub fn to_bytes(&self) -> [u8; AUTH_SIZE] {
        let mut out = [0_u8; AUTH_SIZE];
        out[..DIGEST_LEN].copy_from_slice(&self.next_key_hash);
        out[DIGEST_LEN..].copy_from_slice(&self.sig.to_bytes());
        out
    }

    /// Decode from the 288-byte wire form.
    ///
    /// # Errors
    /// Returns `None` when the slice is not exactly [`AUTH_SIZE`] long.
    pub fn from_bytes(bytes: &[u8]) -> Option<Self> {
        if bytes.len() != AUTH_SIZE {
            return None;
        }
        let mut next_key_hash = [0_u8; DIGEST_LEN];
        next_key_hash.copy_from_slice(&bytes[..DIGEST_LEN]);
        let sig = HashChainSig::from_bytes(&bytes[DIGEST_LEN..])?;
        Some(Self {
            next_key_hash,
            sig,
        })
    }
}

/// A deterministic signer for one hash-chain account.
///
/// The account is derived from a 32-byte master seed; the public
/// registration is `(label, K_0, address)`.
#[derive(Clone, Debug)]
pub struct Account {
    master_seed: [u8; 32],
    label: [u8; DIGEST_LEN],
    initial_key_hash: [u8; DIGEST_LEN],
    address: [u8; 20],
}

impl Account {
    /// Derive a deterministic account from a 64-bit seed (evaluation and
    /// loadgen shape; production derives the master seed from an HSM).
    #[must_use]
    pub fn from_seed(seed: u64) -> Self {
        let mut buf = [0_u8; MASTER_DOMAIN.len() + 8];
        buf[..MASTER_DOMAIN.len()].copy_from_slice(MASTER_DOMAIN);
        buf[MASTER_DOMAIN.len()..].copy_from_slice(&seed.to_le_bytes());
        let master_seed: [u8; 32] = *blake3::hash(&buf).as_bytes();
        Self::from_master_seed(master_seed)
    }

    /// Derive a deterministic account from a 32-byte master seed.
    #[must_use]
    pub fn from_master_seed(master_seed: [u8; 32]) -> Self {
        let mut lbl_buf = [0_u8; LABEL_DOMAIN.len() + 32];
        lbl_buf[..LABEL_DOMAIN.len()].copy_from_slice(LABEL_DOMAIN);
        lbl_buf[LABEL_DOMAIN.len()..].copy_from_slice(&master_seed);
        let label: [u8; DIGEST_LEN] = blake3::hash(&lbl_buf).as_bytes()[..DIGEST_LEN]
            .try_into()
            .unwrap_or([0; DIGEST_LEN]);
        let initial_key_hash = key_hash(&master_seed, &label, 0);
        let mut addr_buf = [0_u8; 32];
        addr_buf[..16].copy_from_slice(&label);
        addr_buf[16..32].copy_from_slice(&initial_key_hash);
        let address: [u8; 20] = blake3::hash(&addr_buf).as_bytes()[12..32]
            .try_into()
            .unwrap_or([0; 20]);
        Self {
            master_seed,
            label,
            initial_key_hash,
            address,
        }
    }

    /// The account's 16-byte random label (domain separator bound into
    /// every hash input).
    #[must_use]
    pub fn label(&self) -> [u8; DIGEST_LEN] {
        self.label
    }

    /// The account's initial public key state `K_0`.
    #[must_use]
    pub fn initial_key_hash(&self) -> [u8; DIGEST_LEN] {
        self.initial_key_hash
    }

    /// The account identifier: `BLAKE3(label || K_0)[12..32]`
    /// (commonware's EVM-style derivation).
    #[must_use]
    pub fn address(&self) -> [u8; 20] {
        self.address
    }

    /// Public key state `K_c` at counter `c`.
    #[must_use]
    pub fn key_hash(&self, counter: u64) -> [u8; DIGEST_LEN] {
        if counter == 0 {
            return self.initial_key_hash;
        }
        key_hash(&self.master_seed, &self.label, counter)
    }

    /// Sign one 32-byte message at `counter`, committing `next_key_hash`
    /// (normally `K_{counter + 1}`).
    ///
    /// Cost profile: ~3,978 salt-grinding hashes (average) + 2,585 chain
    /// steps (the digit sum) + the next-key derivation (4,080 step
    /// hashes at the *signer*), all vectorizable keyed BLAKE3.
    #[must_use]
    pub fn sign(
        &self,
        counter: u64,
        next_key_hash: [u8; DIGEST_LEN],
        msg: &[u8; 32],
    ) -> HashChainSig {
        // 1) Salt grinding until the digest's 16 bytes sum to TARGET_SUM.
        let mut salt_buf = Vec::with_capacity(SALT_DOMAIN.len() + 32 + 8 + DIGEST_LEN + 32);
        salt_buf.extend_from_slice(SALT_DOMAIN);
        salt_buf.extend_from_slice(&self.master_seed);
        salt_buf.extend_from_slice(&counter.to_le_bytes());
        salt_buf.extend_from_slice(&next_key_hash);
        salt_buf.extend_from_slice(msg);
        let salt_base: [u8; DIGEST_LEN] = blake3::hash(&salt_buf).as_bytes()[..DIGEST_LEN]
            .try_into()
            .unwrap_or([0; DIGEST_LEN]);

        let mut attempt: u64 = 0;
        let (winning_salt, winning_digits) = 'grind: loop {
            for lane in 0..16_u64 {
                let mut salt = salt_base;
                let a_le = (attempt + lane).to_le_bytes();
                for j in 0..8 {
                    salt[j] ^= a_le[j];
                }
                let input = msg_input(&self.label, counter, &salt, &next_key_hash, msg);
                let digest: [u8; DIGEST_LEN] = blake3::hash(&input).as_bytes()[..DIGEST_LEN]
                    .try_into()
                    .unwrap_or([0; DIGEST_LEN]);
                if digit_sum(&digest) == TARGET_SUM {
                    break 'grind (salt, digest);
                }
            }
            attempt += 16;
        };

        // 2) Walk each chain from its secret start to position d_i.
        let mut chains = [[0_u8; DIGEST_LEN]; CHAINS];
        for i in 0..CHAINS {
            let d = winning_digits[i];
            if d == 0 {
                chains[i] = chain_start(&self.master_seed, counter, i as u8);
                continue;
            }
            let key = chain_key(&self.label, counter, i as u8);
            let start = chain_start(&self.master_seed, counter, i as u8);
            chains[i] = walk(&key, &start, 0, usize::from(d));
        }

        HashChainSig {
            chains,
            salt: winning_salt,
        }
    }

    /// Convenience: sign and return the full 288-byte auth payload
    /// (signature plus the committed next key hash).
    #[must_use]
    pub fn sign_auth(&self, counter: u64, msg: &[u8; 32]) -> HashChainAuth {
        let next_key_hash = self.key_hash(counter + 1);
        let sig = self.sign(counter, next_key_hash, msg);
        HashChainAuth {
            next_key_hash,
            sig,
        }
    }
}

/// Borrowed inputs for verifying one WOTS+C hash-chain signature.
pub struct VerifyItem<'a> {
    /// Signer's label.
    pub label: [u8; DIGEST_LEN],
    /// Signature counter (must match the verifier's expected counter).
    pub counter: u64,
    /// Committed next key hash `K_{c+1}` from the auth payload.
    pub next_key_hash: [u8; DIGEST_LEN],
    /// Expected (stored) key hash `K_c` — the public key state.
    pub expected_key_hash: [u8; DIGEST_LEN],
    /// The 32-byte message being authenticated (e.g. an anchor root).
    pub msg: &'a [u8; 32],
    /// The 272-byte signature.
    pub sig: &'a HashChainSig,
}

/// Verify one WOTS+C signature against `expected_key_hash`.
///
/// Walks `sum(255 − d_i) = 1,495` chain steps (the −27% verifier win)
/// plus two hashes (message digest and key-hash commitment) — all
/// vectorizable keyed BLAKE3.
#[must_use]
pub fn verify_one(item: &VerifyItem<'_>) -> bool {
    // 1) Re-derive the ground message digest and check the target sum.
    let input = msg_input(
        &item.label,
        item.counter,
        &item.sig.salt,
        &item.next_key_hash,
        item.msg,
    );
    let digest: [u8; DIGEST_LEN] = blake3::hash(&input).as_bytes()[..DIGEST_LEN]
        .try_into()
        .unwrap_or([0; DIGEST_LEN]);
    if digit_sum(&digest) != TARGET_SUM {
        return false;
    }

    // 2) Walk each chain from its revealed position to the end (255).
    let mut pk_input = [0_u8; PK_INPUT_LEN];
    pk_input[..16].copy_from_slice(&item.label);
    pk_input[16..24].copy_from_slice(&item.counter.to_le_bytes());
    for i in 0..CHAINS {
        let d = digest[i];
        let key = chain_key(&item.label, item.counter, i as u8);
        let end = walk(
            &key,
            &item.sig.chains[i],
            u32::from(d),
            usize::from(STEPS - d),
        );
        pk_input[24 + i * DIGEST_LEN..24 + (i + 1) * DIGEST_LEN].copy_from_slice(&end);
    }

    // 3) The chain ends must commit to the stored public key state.
    let computed: [u8; DIGEST_LEN] = blake3::hash(&pk_input).as_bytes()[..DIGEST_LEN]
        .try_into()
        .unwrap_or([0; DIGEST_LEN]);
    computed == item.expected_key_hash
}

#[cfg(test)]
mod tests {
    use super::*;

    fn account(seed: u64) -> Account {
        Account::from_seed(seed)
    }

    #[test]
    fn sign_verify_roundtrip_and_state_advance() {
        let acct = account(7);
        let msg = [42_u8; 32];
        let auth = acct.sign_auth(0, &msg);
        assert_eq!(auth.next_key_hash, acct.key_hash(1));

        let item = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: acct.initial_key_hash(),
            msg: &msg,
            sig: &auth.sig,
        };
        assert!(verify_one(&item), "valid signature verifies");

        // rollover: second signature verifies against the ADVANCED state.
        let msg2 = [43_u8; 32];
        let auth2 = acct.sign_auth(1, &msg2);
        let item2 = VerifyItem {
            label: acct.label(),
            counter: 1,
            next_key_hash: auth2.next_key_hash,
            expected_key_hash: auth.next_key_hash,
            msg: &msg2,
            sig: &auth2.sig,
        };
        assert!(verify_one(&item2));
    }

    #[test]
    fn wrong_key_hash_rejected() {
        let acct = account(9);
        let msg = [1_u8; 32];
        let auth = acct.sign_auth(0, &msg);
        let mut item = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: acct.initial_key_hash(),
            msg: &msg,
            sig: &auth.sig,
        };
        item.expected_key_hash = acct.key_hash(1);
        assert!(!verify_one(&item));
    }

    #[test]
    fn tampered_message_rejected() {
        let acct = account(11);
        let msg = [2_u8; 32];
        let auth = acct.sign_auth(0, &msg);
        let mut bad = [3_u8; 32];
        bad[0] = msg[0] ^ 1;
        let item = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: acct.initial_key_hash(),
            msg: &bad,
            sig: &auth.sig,
        };
        assert!(!verify_one(&item));
    }

    #[test]
    fn tampered_next_key_hash_and_signature_rejected() {
        let acct = account(12);
        let msg = [4_u8; 32];
        let auth = acct.sign_auth(0, &msg);
        let mut nkh = auth.next_key_hash;
        nkh[0] ^= 1;
        let item = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: nkh,
            expected_key_hash: acct.initial_key_hash(),
            msg: &msg,
            sig: &auth.sig,
        };
        assert!(!verify_one(&item));

        let mut sig = auth.sig.clone();
        sig.chains[0][0] ^= 1;
        let item2 = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: acct.initial_key_hash(),
            msg: &msg,
            sig: &sig,
        };
        assert!(!verify_one(&item2));
    }

    #[test]
    fn cross_account_signature_rejected() {
        let signer = account(21);
        let other = account(22);
        let msg = [6_u8; 32];
        let auth = signer.sign_auth(0, &msg);
        let item = VerifyItem {
            label: other.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: other.initial_key_hash(),
            msg: &msg,
            sig: &auth.sig,
        };
        assert!(!verify_one(&item));
    }

    #[test]
    fn wire_format_roundtrip() {
        let acct = account(31);
        let auth = acct.sign_auth(0, &[7_u8; 32]);
        let bytes = auth.to_bytes();
        assert_eq!(bytes.len(), AUTH_SIZE);
        let back = HashChainAuth::from_bytes(&bytes).expect("decodes");
        assert_eq!(back, auth);
        assert!(HashChainAuth::from_bytes(&bytes[..287]).is_none());
        let sig_bytes = auth.sig.to_bytes();
        assert_eq!(sig_bytes.len(), SIG_SIZE);
        let sig_back = HashChainSig::from_bytes(&sig_bytes).expect("decodes");
        assert_eq!(sig_back, auth.sig);
    }

    #[test]
    fn grinding_hits_target_sum() {
        let acct = account(41);
        let auth = acct.sign_auth(0, &[8_u8; 32]);
        let input = msg_input(
            &acct.label(),
            0,
            &auth.sig.salt,
            &auth.next_key_hash,
            &[8_u8; 32],
        );
        let digest: [u8; DIGEST_LEN] = blake3::hash(&input).as_bytes()[..DIGEST_LEN]
            .try_into()
            .unwrap_or([0; DIGEST_LEN]);
        assert_eq!(digit_sum(&digest), TARGET_SUM);
    }

    #[test]
    fn deterministic_across_implementations_of_seed() {
        let a = account(77);
        let b = account(77);
        assert_eq!(a.address(), b.address());
        assert_eq!(a.key_hash(3), b.key_hash(3));
        let auth_a = a.sign_auth(0, &[9_u8; 32]);
        let auth_b = b.sign_auth(0, &[9_u8; 32]);
        assert_eq!(auth_a, auth_b);
    }

    #[test]
    fn chain_state_is_counter_bound() {
        let acct = account(88);
        assert_ne!(acct.key_hash(1), acct.key_hash(2));
        assert_ne!(acct.key_hash(1), acct.key_hash(0));
    }

    #[test]
    fn sizes_match_the_pr_6086_wire_format() {
        // 288-byte steady-state auth, exactly as in the reference stack.
        assert_eq!(AUTH_SIZE, 288);
        assert_eq!(SIG_SIZE, 272);
        assert_eq!(CHAINS, 16);
        assert_eq!(STEPS, 255);
        assert_eq!(TARGET_SUM, 2_585);
    }
}
