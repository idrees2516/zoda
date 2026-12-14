//! WOTS+C core: stateful hash chains over keyed BLAKE3.
//!
//! Ported from the `perp-options-clob/pq-sig` reference (itself from
//! commonwarexyz/monorepo PR #6086) with zoda domain strings. All
//! buffers are fixed-size; everything is deterministic.
//!
//! The hash layer is [`zoda_math::blake3`] — the in-crate BLAKE3 with
//! the 16-lane AVX-512 vertical engine. The hot paths (key derivation,
//! the 16 chain walks of a signature, verifier walks, salt grinding)
//! run through the x16 kernels:
//!
//! - `key_hash` (K_c): all 16 chains stepped 255 positions in ONE
//!   register-resident `step_wots_x16` pass;
//! - `sign`/`verify_one`: min-step lane scheduling — step all active
//!   chains by the smallest remaining distance, retire finished lanes,
//!   finish at most one leftover lane on the scalar path;
//! - salt grinding: 16 candidate digests per round via `hash_x16`.
//!
//! The `blake3` crate remains as a **dev-dependency only**, used by the
//! cross-validation tests to prove byte-for-byte equality of digests.

use zoda_math::blake3::{
    derive_chain_keys_x16, hash, hash_x16, step_chain_single, step_wots_x16, WotsLanesX16,
};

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

/// Truncated 16-byte digest of a one-shot hash.
#[inline]
fn hash16(msg: &[u8]) -> [u8; DIGEST_LEN] {
    let d = hash(msg);
    let mut out = [0u8; DIGEST_LEN];
    out.copy_from_slice(&d[..DIGEST_LEN]);
    out
}

/// Per-(label, counter) prefix words for the 16-lane key derivation.
fn prefix_words(label: &[u8; DIGEST_LEN], counter: u64) -> [u32; 6] {
    [
        u32::from_le_bytes(label[0..4].try_into().unwrap_or([0; 4])),
        u32::from_le_bytes(label[4..8].try_into().unwrap_or([0; 4])),
        u32::from_le_bytes(label[8..12].try_into().unwrap_or([0; 4])),
        u32::from_le_bytes(label[12..16].try_into().unwrap_or([0; 4])),
        counter as u32,
        (counter >> 32) as u32,
    ]
}

/// Secret chain starts for all 16 chains at `counter`:
/// `BLAKE3(master_seed ‖ counter_le ‖ i)[..16]`.
fn secret_starts(master_seed: &[u8; 32], counter: u64) -> [[u8; DIGEST_LEN]; CHAINS] {
    let mut starts = [[0u8; DIGEST_LEN]; CHAINS];
    for (i, start) in starts.iter_mut().enumerate() {
        let mut buf = [0_u8; 41];
        buf[..32].copy_from_slice(master_seed);
        buf[32..40].copy_from_slice(&counter.to_le_bytes());
        buf[40] = i as u8;
        *start = hash16(&buf);
    }
    starts
}

/// Load lane `lane` of a [`WotsLanesX16`] with `(val, pos)`.
fn set_lane(lanes: &mut WotsLanesX16, lane: usize, pos: u32, val: &[u8; DIGEST_LEN]) {
    for w in 0..4 {
        lanes.val[w][lane] = u32::from_le_bytes(val[w * 4..w * 4 + 4].try_into().unwrap_or([0; 4]));
    }
    lanes.pos[lane] = pos;
}

/// Extract lane `lane`'s current chain value.
fn extract_lane(lanes: &WotsLanesX16, lane: usize) -> [u8; DIGEST_LEN] {
    let mut out = [0u8; DIGEST_LEN];
    for w in 0..4 {
        out[w * 4..w * 4 + 4].copy_from_slice(&lanes.val[w][lane].to_le_bytes());
    }
    out
}

/// Extract lane `lane`'s 32-byte chain key.
fn extract_lane_key(lanes: &WotsLanesX16, lane: usize) -> [u8; 32] {
    let mut out = [0u8; 32];
    for w in 0..8 {
        out[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
    }
    out
}

/// Walk `steps` chain steps from `val` at position `pos` on one chain
/// (the scalar single-chain path, used for at most one leftover lane).
#[inline]
fn walk(key: &[u8; 32], val: &[u8; DIGEST_LEN], pos: u32, steps: usize) -> [u8; DIGEST_LEN] {
    let mut buf = [0_u8; 64];
    buf[44..60].copy_from_slice(val);
    buf[60..64].copy_from_slice(&pos.to_le_bytes());
    step_chain_single(key, &mut buf, steps);
    let mut out = [0u8; DIGEST_LEN];
    out.copy_from_slice(&buf[44..60]);
    out
}

/// Key hash `K_c`: `BLAKE3(label ‖ counter_le ‖ chain_ends)[..16]` where
/// `chain_ends` are the 16 chain values after 255 steps — the public key
/// state of the account at counter `c`. All 16 chains step in ONE
/// `step_wots_x16` pass.
fn key_hash_raw(master_seed: &[u8; 32], label: &[u8; DIGEST_LEN], counter: u64) -> [u8; DIGEST_LEN] {
    let prefix = prefix_words(label, counter);
    let starts = secret_starts(master_seed, counter);
    let mut lanes = WotsLanesX16::default();
    derive_chain_keys_x16(&prefix, &mut lanes.key);
    for (i, start) in starts.iter().enumerate() {
        set_lane(&mut lanes, i, 0, &start);
    }
    step_wots_x16(&mut lanes, usize::from(STEPS));
    let mut pk_input = [0_u8; PK_INPUT_LEN];
    pk_input[..16].copy_from_slice(label);
    pk_input[16..24].copy_from_slice(&counter.to_le_bytes());
    for i in 0..CHAINS {
        let end = extract_lane(&lanes, i);
        pk_input[24 + i * DIGEST_LEN..24 + (i + 1) * DIGEST_LEN].copy_from_slice(&end);
    }
    hash16(&pk_input)
}

/// Message-digest input: `label ‖ counter_le ‖ salt ‖ next_key_hash ‖ msg`.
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

/// Walk all 16 chains from their per-lane starts to per-lane targets
/// (min-step lane scheduling; at most one lane finishes on the scalar
/// path). Returns the 16 revealed chain values.
fn walk_chains_to_targets(
    prefix: &[u32; 6],
    starts: &[[u8; DIGEST_LEN]; CHAINS],
    targets: &[u8; DIGEST_LEN],
) -> [[u8; DIGEST_LEN]; CHAINS] {
    let mut lanes = WotsLanesX16::default();
    derive_chain_keys_x16(prefix, &mut lanes.key);
    let mut chains = *starts;
    let mut rem = [0u16; CHAINS];
    let mut active = 0usize;
    for (i, (&start, &target)) in starts.iter().zip(targets.iter()).enumerate() {
        set_lane(&mut lanes, i, 0, &start);
        let d = u16::from(target);
        rem[i] = d;
        if d > 0 {
            active += 1;
        }
    }
    while active >= 2 {
        let mut min_step = u16::MAX;
        for &r in &rem {
            if r > 0 && r < min_step {
                min_step = r;
            }
        }
        step_wots_x16(&mut lanes, min_step as usize);
        for i in 0..CHAINS {
            if rem[i] > 0 {
                rem[i] -= min_step;
                if rem[i] == 0 {
                    chains[i] = extract_lane(&lanes, i);
                    active -= 1;
                }
            }
        }
    }
    for i in 0..CHAINS {
        if rem[i] > 0 {
            let key = extract_lane_key(&lanes, i);
            let cur = extract_lane(&lanes, i);
            chains[i] = walk(&key, &cur, lanes.pos[i], rem[i] as usize);
        }
    }
    chains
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
/// `next_key_hash ‖ sig`.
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
        let master_seed: [u8; 32] = hash(&buf);
        Self::from_master_seed(master_seed)
    }

    /// Derive a deterministic account from a 32-byte master seed.
    #[must_use]
    pub fn from_master_seed(master_seed: [u8; 32]) -> Self {
        let mut lbl_buf = [0_u8; LABEL_DOMAIN.len() + 32];
        lbl_buf[..LABEL_DOMAIN.len()].copy_from_slice(LABEL_DOMAIN);
        lbl_buf[LABEL_DOMAIN.len()..].copy_from_slice(&master_seed);
        let label = hash16(&lbl_buf);
        let initial_key_hash = key_hash_raw(&master_seed, &label, 0);
        let mut addr_buf = [0_u8; 32];
        addr_buf[..16].copy_from_slice(&label);
        addr_buf[16..32].copy_from_slice(&initial_key_hash);
        let mut address = [0u8; 20];
        address.copy_from_slice(&hash(&addr_buf)[12..32]);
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

    /// The account identifier: `BLAKE3(label ‖ K_0)[12..32]`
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
        key_hash_raw(&self.master_seed, &self.label, counter)
    }

    /// Sign one 32-byte message at `counter`, committing `next_key_hash`
    /// (normally `K_{counter + 1}`).
    ///
    /// Cost profile: ~3,978 salt-grinding hashes (average, 16 per round
    /// via `hash_x16`) + 2,585 chain steps (the digit sum) + the
    /// next-key derivation (4,080 step hashes) — all 16-lane AVX-512
    /// BLAKE3 under the zoda-math engine.
    #[must_use]
    pub fn sign(
        &self,
        counter: u64,
        next_key_hash: [u8; DIGEST_LEN],
        msg: &[u8; 32],
    ) -> HashChainSig {
        // 1) Salt grinding until the digest's 16 bytes sum to TARGET_SUM,
        //    16 candidate digests per round through the x16 engine.
        let mut salt_buf = Vec::with_capacity(SALT_DOMAIN.len() + 32 + 8 + DIGEST_LEN + 32);
        salt_buf.extend_from_slice(SALT_DOMAIN);
        salt_buf.extend_from_slice(&self.master_seed);
        salt_buf.extend_from_slice(&counter.to_le_bytes());
        salt_buf.extend_from_slice(&next_key_hash);
        salt_buf.extend_from_slice(msg);
        let salt_base = hash16(&salt_buf);

        let base_msg = msg_input(&self.label, counter, &salt_base, &next_key_hash, msg);
        let mut msg_bufs = [base_msg; 16];
        let mut salts = [salt_base; 16];
        let mut attempt: u64 = 0;
        let (winning_salt, winning_digits) = 'grind: loop {
            for lane in 0..16_u64 {
                let mut salt = salt_base;
                let a_le = (attempt + lane).to_le_bytes();
                for j in 0..8 {
                    salt[j] ^= a_le[j];
                }
                salts[lane as usize] = salt;
                msg_bufs[lane as usize][24..40].copy_from_slice(&salt);
            }
            let refs: [&[u8]; 16] = std::array::from_fn(|i| msg_bufs[i].as_slice());
            let digests = hash_x16(refs);
            for (lane, digest) in digests.iter().enumerate() {
                let digits: [u8; DIGEST_LEN] =
                    digest[..DIGEST_LEN].try_into().unwrap_or([0; DIGEST_LEN]);
                if digit_sum(&digits) == TARGET_SUM {
                    break 'grind (salts[lane], digits);
                }
            }
            attempt += 16;
        };

        // 2) Walk each chain from its secret start to position d_i.
        let prefix = prefix_words(&self.label, counter);
        let starts = secret_starts(&self.master_seed, counter);
        let chains = walk_chains_to_targets(&prefix, &starts, &winning_digits);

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
/// plus two hashes — the walks run through the 16-lane AVX-512 engine
/// with min-step lane scheduling.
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
    let digest = hash16(&input);
    if digit_sum(&digest) != TARGET_SUM {
        return false;
    }

    // 2) Walk each chain from its revealed position to the end (255):
    //    per-lane target = 255 - d_i, per-lane start = the revealed value
    //    at position d_i.
    let prefix = prefix_words(&item.label, item.counter);
    let mut lanes = WotsLanesX16::default();
    derive_chain_keys_x16(&prefix, &mut lanes.key);
    let mut rem = [0u16; CHAINS];
    let mut ends = [[0u8; DIGEST_LEN]; CHAINS];
    let mut active = 0usize;
    for i in 0..CHAINS {
        let d = u32::from(digest[i]);
        set_lane(&mut lanes, i, d, &item.sig.chains[i]);
        let r = u16::from(STEPS - digest[i]);
        rem[i] = r;
        ends[i] = item.sig.chains[i];
        if r > 0 {
            active += 1;
        }
    }
    while active >= 2 {
        let mut min_step = u16::MAX;
        for &r in &rem {
            if r > 0 && r < min_step {
                min_step = r;
            }
        }
        step_wots_x16(&mut lanes, min_step as usize);
        for i in 0..CHAINS {
            if rem[i] > 0 {
                rem[i] -= min_step;
                if rem[i] == 0 {
                    ends[i] = extract_lane(&lanes, i);
                    active -= 1;
                }
            }
        }
    }
    for i in 0..CHAINS {
        if rem[i] > 0 {
            let key = extract_lane_key(&lanes, i);
            let cur = extract_lane(&lanes, i);
            ends[i] = walk(&key, &cur, lanes.pos[i], rem[i] as usize);
        }
    }

    // 3) The chain ends must commit to the stored public key state.
    let mut pk_input = [0_u8; PK_INPUT_LEN];
    pk_input[..16].copy_from_slice(&item.label);
    pk_input[16..24].copy_from_slice(&item.counter.to_le_bytes());
    for (i, end) in ends.iter().enumerate() {
        pk_input[24 + i * DIGEST_LEN..24 + (i + 1) * DIGEST_LEN].copy_from_slice(end);
    }
    hash16(&pk_input) == item.expected_key_hash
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
        let digest = hash16(&input);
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
        assert_eq!(AUTH_SIZE, 288);
        assert_eq!(SIG_SIZE, 272);
        assert_eq!(CHAINS, 16);
        assert_eq!(STEPS, 255);
        assert_eq!(TARGET_SUM, 2_585);
    }
}

/// Cross-validation against the reference `blake3` crate (dev-dependency):
/// every digest the account machinery computes must be byte-identical to
/// the reference implementation, proving the in-crate 16-lane engine
/// (and its scalar core) against audited upstream code.
#[cfg(test)]
mod cross_validation {
    use super::*;

    fn payload(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                (x >> 32) as u8
            })
            .collect()
    }

    #[test]
    fn hash_matches_reference_blake3() {
        for len in [
            0usize, 1, 2, 25, 41, 64, 65, 88, 130, 280, 512, 1024, 1025, 2048, 5000, 16384,
        ] {
            let msg = payload(len, 0xDEAD_BEEF_CAFE_1234);
            assert_eq!(
                hash(&msg),
                *blake3::hash(&msg).as_bytes(),
                "hash mismatch at len {len}"
            );
        }
    }

    #[test]
    fn keyed_hash_matches_reference_blake3() {
        let key = [0x5Au8; 32];
        let mut buf = [0u8; 64];
        buf[44..60].copy_from_slice(&[0x42u8; 16]);
        buf[60..64].copy_from_slice(&7u32.to_le_bytes());
        let d = zoda_math::blake3::keyed_hash(&key, &buf);
        assert_eq!(d, *blake3::keyed_hash(&key, &buf).as_bytes());
        let mut buf2 = [0u8; 44];
        buf2[..41].copy_from_slice(&payload(41, 99));
        let d2 = zoda_math::blake3::keyed_hash(&key, &buf2);
        assert_eq!(d2, *blake3::keyed_hash(&key, &buf2).as_bytes());
    }

    #[test]
    fn hash_x16_matches_reference_blake3() {
        let msgs: Vec<Vec<u8>> = (0..16)
            .map(|i| payload(88, 0x1234_5678_9ABC_DEF0 + i as u64))
            .collect();
        let refs: [&[u8]; 16] = std::array::from_fn(|i| msgs[i].as_slice());
        let got = hash_x16(refs);
        for (i, digest) in got.iter().enumerate() {
            assert_eq!(
                *digest,
                *blake3::hash(msgs[i].as_slice()).as_bytes(),
                "lane {i}"
            );
        }
    }

    #[test]
    fn step_wots_lanes_match_reference_keyed_hash() {
        let prefix = [11u32, 22, 33, 44, 55, 66];
        let mut lanes = WotsLanesX16::default();
        derive_chain_keys_x16(&prefix, &mut lanes.key);
        // reference keys
        let mut prefix_buf = [0u8; 25];
        for w in 0..6 {
            prefix_buf[w * 4..w * 4 + 4].copy_from_slice(&prefix[w].to_le_bytes());
        }
        for lane in 0..16 {
            let mut k_in = prefix_buf;
            k_in[24] = lane as u8;
            let k_ref = *blake3::hash(&k_in).as_bytes();
            let mut k_got = [0u8; 32];
            for w in 0..8 {
                k_got[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
            }
            assert_eq!(k_got, k_ref, "chain key lane {lane}");
        }
        // reference chain steps
        let val = [(3u8).wrapping_mul(29).wrapping_add(7); 16];
        for lane in 0..16 {
            for w in 0..4 {
                lanes.val[w][lane] =
                    u32::from_le_bytes(val[w * 4..w * 4 + 4].try_into().unwrap_or([0; 4]));
            }
            lanes.pos[lane] = 5;
        }
        step_wots_x16(&mut lanes, 61);
        for lane in 0..16 {
            let mut k_got = [0u8; 32];
            for w in 0..8 {
                k_got[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
            }
            let mut buf = [0u8; 64];
            buf[44..60].copy_from_slice(&val);
            buf[60..64].copy_from_slice(&5u32.to_le_bytes());
            let mut cur = buf;
            for _ in 0..61 {
                let d = blake3::keyed_hash(&k_got, &cur);
                cur[44..60].copy_from_slice(&d.as_bytes()[..16]);
                let pos = u32::from_le_bytes([
                    cur[60], cur[61], cur[62], cur[63],
                ]) + 1;
                cur[60..64].copy_from_slice(&pos.to_le_bytes());
            }
            let mut got = [0u8; 16];
            for w in 0..4 {
                got[w * 4..w * 4 + 4].copy_from_slice(&lanes.val[w][lane].to_le_bytes());
            }
            assert_eq!(got.as_slice(), &cur[44..60], "lane {lane}");
            assert_eq!(lanes.pos[lane], 5 + 61);
        }
    }

    #[test]
    fn account_key_hash_matches_pure_blake3_reference() {
        // K_2 recomputed with the reference crate, straight from the spec.
        let acct = Account::from_seed(12345);
        let counter = 2u64;
        let master = acct.master_seed_bytes();
        let label = acct.label();
        let mut ends = [[0u8; 16]; 16];
        for i in 0..16 {
            // chain key
            let mut k_in = [0u8; 25];
            k_in[..16].copy_from_slice(&label);
            k_in[16..24].copy_from_slice(&counter.to_le_bytes());
            k_in[24] = i as u8;
            let key = *blake3::hash(&k_in).as_bytes();
            // start
            let mut s_in = [0u8; 41];
            s_in[..32].copy_from_slice(&master);
            s_in[32..40].copy_from_slice(&counter.to_le_bytes());
            s_in[40] = i as u8;
            let mut cur = [0u8; 16];
            cur.copy_from_slice(&blake3::hash(&s_in).as_bytes()[..16]);
            // 255 steps
            for pos in 0u32..255 {
                let mut block = [0u8; 64];
                block[44..60].copy_from_slice(&cur);
                block[60..64].copy_from_slice(&pos.to_le_bytes());
                cur.copy_from_slice(&blake3::keyed_hash(&key, &block).as_bytes()[..16]);
            }
            ends[i] = cur;
        }
        let mut pk_in = [0u8; 280];
        pk_in[..16].copy_from_slice(&label);
        pk_in[16..24].copy_from_slice(&counter.to_le_bytes());
        for (i, end) in ends.iter().enumerate() {
            pk_in[24 + i * 16..24 + (i + 1) * 16].copy_from_slice(end);
        }
        let expected: [u8; 16] =
            blake3::hash(&pk_in).as_bytes()[..16].try_into().unwrap_or([0; 16]);
        assert_eq!(acct.key_hash(2), expected);
    }
}

#[cfg(test)]
impl Account {
    /// Test-only access to the master seed (cross-validation oracle).
    fn master_seed_bytes(&self) -> [u8; 32] {
        self.master_seed
    }
}
