//! BLAKE3 (the BLAKE3 specification) with a 16-lane AVX-512F multi-buffer
//! engine — the vectorized-hash backbone of the zoda DA stack.
//!
//! Two layers live here:
//!
//! 1. A **portable scalar core** implementing the BLAKE3 specification
//!    exactly (chunk CV chaining, parent Merkle tree, keyed mode,
//!    key derivation). It is the correctness oracle for everything else
//!    and is validated against the official BLAKE3 test vectors.
//! 2. A **16-lane vertical engine**: sixteen independent BLAKE3
//!    compressions held *simultaneously* in word-major vector form —
//!    register `w` holds state word `w` of all 16 lanes — so one
//!    `AVX-512F` register set performs a full compression round for
//!    16 hash chains at once (the PR #6086 "x16" technique). Runtime
//!    dispatch mirrors zoda-erasure/zoda-settlement: `avx512f` is
//!    detected once; without it every x16 entry point falls back to the
//!    scalar core per lane, byte-for-byte identical.
//!
//! Public surface used by the settlement DA stack:
//! - [`hash`] / [`keyed_hash`] / [`derive_key`] — one-shot digests;
//! - [`hash_x16`] — 16 equal-length messages in one vertical pass
//!   (the shard-digest batch of `ShardedBatch::encode`, WOTS+C salt
//!   grinding);
//! - [`WotsLanesX16`] + [`step_wots_x16`] / [`step_chain_single`] /
//!   [`derive_chain_keys_x16`] — register-resident WOTS+C chain
//!   stepping over keyed zero-prefix 64-byte blocks
//!   (`keyed_hash(K, [0u8;44] ‖ val[16] ‖ pos_le[4])[..16]`).
//!
//! Security posture: the BLAKE3 G function is an ARX map over public
//! constants (SHA-256 IV, fixed message permutation) — message and key
//! contents never influence control flow.

/// BLAKE3 IV (= SHA-256 initial state).
const IV: [u32; 8] = [
    0x6A09_E667, 0xBB67_AE85, 0x3C6E_F372, 0xA54F_F53A, 0x510E_527F, 0x9B05_688C, 0x1F83_D9AB,
    0x5BE0_CD19,
];

const CHUNK_START: u32 = 1 << 0;
const CHUNK_END: u32 = 1 << 1;
const PARENT: u32 = 1 << 2;
const ROOT: u32 = 1 << 3;
const KEYED_HASH: u32 = 1 << 4;
const DERIVE_KEY_CONTEXT: u32 = 1 << 5;
const DERIVE_KEY_MATERIAL: u32 = 1 << 6;

/// Official BLAKE3 message permutation: `m'[i] = m[σ(i)]` (the spec
/// constant; the compiled rounds use `MSG_SCHEDULE`, and the unit test
/// proves the two are the same permutation powers).
#[cfg_attr(not(test), allow(dead_code))]
const MSG_PERMUTATION: [usize; 16] = [2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8];

/// Message indices used by each of the 7 rounds when message words are
/// relabelled instead of permuted: round `r` consumes word
/// `MSG_SCHEDULE[r][j]` of the *original* block in position `j`
/// (`MSG_SCHEDULE[r][j] = σ^r(j)`, verified by a unit test).
const MSG_SCHEDULE: [[usize; 16]; 7] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8],
    [3, 4, 10, 12, 13, 2, 7, 14, 6, 5, 9, 0, 11, 15, 8, 1],
    [10, 7, 12, 9, 14, 3, 13, 15, 4, 0, 11, 2, 5, 8, 1, 6],
    [12, 13, 9, 11, 15, 10, 14, 8, 7, 2, 5, 3, 0, 1, 6, 4],
    [9, 14, 11, 5, 8, 12, 15, 1, 13, 3, 0, 10, 2, 6, 4, 7],
    [11, 15, 5, 0, 1, 9, 8, 6, 14, 10, 2, 12, 3, 4, 7, 13],
];

#[inline(always)]
fn g(state: &mut [u32; 16], a: usize, b: usize, c: usize, d: usize, mx: u32, my: u32) {
    state[a] = state[a].wrapping_add(state[b]).wrapping_add(mx);
    state[d] = (state[d] ^ state[a]).rotate_right(16);
    state[c] = state[c].wrapping_add(state[d]);
    state[b] = (state[b] ^ state[c]).rotate_right(12);
    state[a] = state[a].wrapping_add(state[b]).wrapping_add(my);
    state[d] = (state[d] ^ state[a]).rotate_right(8);
    state[c] = state[c].wrapping_add(state[d]);
    state[b] = (state[b] ^ state[c]).rotate_right(7);
}

/// One BLAKE3 compression. Returns the 16-word state; the first 8 words
/// are the new chaining value (`v[i] ⊕ v[i+8]`), the last 8 are the XOF
/// extension (unused here — zoda only consumes 32-byte digests).
fn compress(
    cv: &[u32; 8],
    block_words: &[u32; 16],
    counter: u64,
    block_len: u32,
    flags: u32,
) -> [u32; 16] {
    let mut state = [
        cv[0],
        cv[1],
        cv[2],
        cv[3],
        cv[4],
        cv[5],
        cv[6],
        cv[7],
        IV[0],
        IV[1],
        IV[2],
        IV[3],
        counter as u32,
        (counter >> 32) as u32,
        block_len,
        flags,
    ];
    let m = *block_words;
    for s in MSG_SCHEDULE.iter() {
        g(&mut state, 0, 4, 8, 12, m[s[0]], m[s[1]]);
        g(&mut state, 1, 5, 9, 13, m[s[2]], m[s[3]]);
        g(&mut state, 2, 6, 10, 14, m[s[4]], m[s[5]]);
        g(&mut state, 3, 7, 11, 15, m[s[6]], m[s[7]]);
        g(&mut state, 0, 5, 10, 15, m[s[8]], m[s[9]]);
        g(&mut state, 1, 6, 11, 12, m[s[10]], m[s[11]]);
        g(&mut state, 2, 7, 8, 13, m[s[12]], m[s[13]]);
        g(&mut state, 3, 4, 9, 14, m[s[14]], m[s[15]]);
    }
    for i in 0..8 {
        state[i] ^= state[i + 8];
        state[i + 8] ^= cv[i];
    }
    state
}

/// Words of a 64-byte block (little-endian).
fn block_words(block: &[u8]) -> [u32; 16] {
    let mut w = [0u32; 16];
    for (i, word) in w.iter_mut().enumerate() {
        let o = i * 4;
        *word = u32::from_le_bytes([block[o], block[o + 1], block[o + 2], block[o + 3]]);
    }
    w
}

/// CV of one chunk (≤ 1024 bytes). `chunk_counter` is the chunk's index
/// in the message; the caller adds ROOT when this chunk *is* the whole
/// message.
fn chunk_cv(
    key_words: &[u32; 8],
    msg: &[u8],
    chunk_counter: u64,
    base_flags: u32,
    root: bool,
) -> [u32; 8] {
    debug_assert!(msg.len() <= 1024);
    let mut cv = *key_words;
    let mut offset = 0usize;
    let mut first = true;
    loop {
        let remaining = msg.len() - offset;
        let take = remaining.min(64);
        let mut block = [0u8; 64];
        block[..take].copy_from_slice(&msg[offset..offset + take]);
        let last = take < 64 || offset + take == msg.len();
        let mut flags = base_flags;
        if first {
            flags |= CHUNK_START;
        }
        if last {
            flags |= CHUNK_END;
            if root {
                flags |= ROOT;
            }
        }
        let out = compress(&cv, &block_words(&block), chunk_counter, take as u32, flags);
        cv = [out[0], out[1], out[2], out[3], out[4], out[5], out[6], out[7]];
        if last {
            return cv;
        }
        offset += take;
        first = false;
    }
}

/// Parent CV over two children (`block = left ‖ right`).
fn parent_cv(
    key_words: &[u32; 8],
    left: &[u32; 8],
    right: &[u32; 8],
    base_flags: u32,
    root: bool,
) -> [u32; 8] {
    let mut block = [0u32; 16];
    block[..8].copy_from_slice(left);
    block[8..].copy_from_slice(right);
    let mut flags = base_flags | PARENT;
    if root {
        flags |= ROOT;
    }
    let out = compress(key_words, &block, 0, 64, flags);
    [out[0], out[1], out[2], out[3], out[4], out[5], out[6], out[7]]
}

/// Largest power of two strictly less than `n` (the BLAKE3 left-subtree
/// rule; `n ≥ 2`).
fn left_subtree_chunks(n: usize) -> usize {
    debug_assert!(n >= 2);
    1 << (usize::BITS - 1 - ((n - 1).leading_zeros()))
}

/// Full BLAKE3 over `msg` under `key_words` and `base_flags`.
fn hash_with(key_words: &[u32; 8], base_flags: u32, msg: &[u8]) -> [u32; 8] {
    if msg.len() <= 1024 {
        return chunk_cv(key_words, msg, 0, base_flags, true);
    }
    // Multi-chunk: every chunk starts from `key_words`; the CV tree follows
    // the BLAKE3 split rule; the ROOT flag lands on the topmost parent.
    let nchunks = msg.len().div_ceil(1024);
    let chunk_cvs: Vec<[u32; 8]> = (0..nchunks)
        .map(|i| {
            let start = i * 1024;
            let end = ((i + 1) * 1024).min(msg.len());
            chunk_cv(key_words, &msg[start..end], i as u64, base_flags, false)
        })
        .collect();
    merge_cvs(key_words, &chunk_cvs, base_flags, true)
}

/// Merge a list of CVs into one, following the BLAKE3 split rule.
fn merge_cvs(key_words: &[u32; 8], cvs: &[[u32; 8]], base_flags: u32, root: bool) -> [u32; 8] {
    debug_assert!(!cvs.is_empty());
    if cvs.len() == 1 {
        return cvs[0];
    }
    let left_len = left_subtree_chunks(cvs.len());
    let left = merge_cvs(key_words, &cvs[..left_len], base_flags, false);
    let right = merge_cvs(key_words, &cvs[left_len..], base_flags, false);
    parent_cv(key_words, &left, &right, base_flags, root)
}

fn words_to_bytes(cv: &[u32; 8]) -> [u8; 32] {
    let mut out = [0u8; 32];
    for (i, w) in cv.iter().enumerate() {
        out[i * 4..i * 4 + 4].copy_from_slice(&w.to_le_bytes());
    }
    out
}

fn bytes_to_words(key: &[u8; 32]) -> [u32; 8] {
    let mut w = [0u32; 8];
    for (i, word) in w.iter_mut().enumerate() {
        *word = u32::from_le_bytes([
            key[i * 4],
            key[i * 4 + 1],
            key[i * 4 + 2],
            key[i * 4 + 3],
        ]);
    }
    w
}

/// BLAKE3 hash (standard mode), 32-byte digest.
#[must_use]
pub fn hash(msg: &[u8]) -> [u8; 32] {
    words_to_bytes(&hash_with(&IV, 0, msg))
}

/// BLAKE3 keyed hash (`key` = 32 bytes), 32-byte digest.
#[must_use]
pub fn keyed_hash(key: &[u8; 32], msg: &[u8]) -> [u8; 32] {
    let key_words = bytes_to_words(key);
    words_to_bytes(&hash_with(&key_words, KEYED_HASH, msg))
}

/// BLAKE3 key derivation (`context` → subkey → keyed material).
#[must_use]
pub fn derive_key(context: &str, material: &[u8]) -> [u8; 32] {
    let context_key = hash_with(&IV, DERIVE_KEY_CONTEXT, context.as_bytes());
    words_to_bytes(&hash_with(&context_key, DERIVE_KEY_MATERIAL, material))
}

// ---------------------------------------------------------------------------
// 16-lane vertical engine
// ---------------------------------------------------------------------------

/// Number of independent streams processed by the vertical engine.
pub const LANES: usize = 16;

/// Word-major 16-lane state for keyed zero-prefix 64-byte WOTS+C BLAKE3
/// hash chains: `keyed_hash(K_chain, [0u8;44] ‖ val[16] ‖ pos_le[4])[..16]`.
///
/// Layout matches the commonware PR #6086 reference: `key[w][lane]` is
/// key word `w` of lane `lane`; `val[w][lane]` the current chain value;
/// `pos[lane]` the per-lane step position.
#[derive(Clone, Debug, Default)]
pub struct WotsLanesX16 {
    /// Per-chain 32-byte keys, word-major across 16 lanes.
    pub key: [[u32; 16]; 8],
    /// Current 16-byte chain values, word-major across 16 lanes.
    pub val: [[u32; 16]; 4],
    /// Step position counters (one per lane).
    pub pos: [u32; 16],
}

/// `steps` chained keyed zero-prefix 64-byte WOTS+C BLAKE3 hashes on one
/// buffer: writes the 16-byte truncated digest into `buf[44..60]` and
/// increments the little-endian `u32` at `buf[60..64]`.
#[inline]
pub fn step_chain_single(key: &[u8; 32], buf: &mut [u8; 64], steps: usize) {
    let key_words = bytes_to_words(key);
    let mut cv_bytes = [0u8; 32];
    for (i, w) in key_words.iter().enumerate() {
        cv_bytes[i * 4..i * 4 + 4].copy_from_slice(&w.to_le_bytes());
    }
    for _ in 0..steps {
        let out = compress(
            &key_words,
            &block_words(buf),
            0,
            64,
            CHUNK_START | CHUNK_END | ROOT | KEYED_HASH,
        );
        let cv: [u32; 8] = out[..8].try_into().unwrap_or([0; 8]);
        cv_bytes = words_to_bytes(&cv);
        buf[44..60].copy_from_slice(&cv_bytes[..16]);
        let pos = u32::from_le_bytes([buf[60], buf[61], buf[62], buf[63]]).wrapping_add(1);
        buf[60..64].copy_from_slice(&pos.to_le_bytes());
    }
}

/// Derive all 16 per-chain keys `K_chain[i] = hash(label ‖ counter_le ‖ i)`
/// into word-major `out_keys` (one vertical pass on AVX-512).
pub fn derive_chain_keys_x16(prefix: &[u32; 6], out_keys: &mut [[u32; 16]; 8]) {
    #[cfg(target_arch = "x86_64")]
    if has_avx512f() {
        // SAFETY: feature checked; writes only into `out_keys`.
        unsafe { x86::derive_chain_keys_x16(prefix, out_keys) };
        return;
    }
    let mut buf = [0u8; 25];
    for (w, word) in prefix.iter().enumerate() {
        buf[w * 4..w * 4 + 4].copy_from_slice(&word.to_le_bytes());
    }
    for lane in 0..16 {
        buf[24] = lane as u8;
        let digest = hash(&buf);
        for (w, out) in out_keys.iter_mut().enumerate() {
            out[lane] = u32::from_le_bytes([
                digest[w * 4],
                digest[w * 4 + 1],
                digest[w * 4 + 2],
                digest[w * 4 + 3],
            ]);
        }
    }
}

/// `steps` register-resident WOTS+C chain steps across all 16 lanes
/// (AVX-512 vertical; scalar per lane otherwise).
#[inline]
pub fn step_wots_x16(lanes: &mut WotsLanesX16, steps: usize) {
    if steps == 0 {
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if has_avx512f() {
        // SAFETY: feature checked; lanes fully owned by the caller.
        unsafe { x86::step_wots_x16(lanes, steps) };
        return;
    }
    for lane in 0..16 {
        let mut key = [0u8; 32];
        for w in 0..8 {
            key[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
        }
        let mut buf = [0u8; 64];
        for w in 0..4 {
            buf[44 + w * 4..48 + w * 4].copy_from_slice(&lanes.val[w][lane].to_le_bytes());
        }
        buf[60..64].copy_from_slice(&lanes.pos[lane].to_le_bytes());
        step_chain_single(&key, &mut buf, steps);
        lanes.pos[lane] = lanes.pos[lane].wrapping_add(steps as u32);
        for w in 0..4 {
            lanes.val[w][lane] = u32::from_le_bytes([
                buf[44 + w * 4],
                buf[45 + w * 4],
                buf[46 + w * 4],
                buf[47 + w * 4],
            ]);
        }
    }
}

/// Hash 16 messages in one vertical pass. Messages must have **equal
/// length** (the shard-digest batch shape); unequal lengths fall back to
/// per-lane scalar hashing so the function never mis-hashes.
#[must_use]
pub fn hash_x16(msgs: [&[u8]; 16]) -> [[u8; 32]; 16] {
    let equal = msgs.windows(2).all(|w| w[0].len() == w[1].len());
    #[cfg(target_arch = "x86_64")]
    if equal && has_avx512f() && msgs[0].len() > 0 {
        let mut out = [[0u8; 32]; 16];
        // SAFETY: feature checked; `msgs` share one length; writes only `out`.
        unsafe { x86::hash_x16(&msgs, &mut out) };
        return out;
    }
    msgs.map(hash)
}

/// Scalar reference for [`hash_x16`] (the portable test oracle).
pub fn hash_x16_scalar(msgs: &[&[u8]; 16]) -> [[u8; 32]; 16] {
    msgs.map(|m| hash(m))
}

// ---------------------------------------------------------------------------
// AVX-512F kernels
// ---------------------------------------------------------------------------

#[cfg(target_arch = "x86_64")]
fn has_avx512f() -> bool {
    std::arch::is_x86_feature_detected!("avx512f")
}

/// Which kernel family the x16 engine dispatches to.
pub fn kernel_name() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if has_avx512f() {
            return "avx512f";
        }
    }
    "scalar"
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::*;
    use core::arch::x86_64::*;

    /// 16-lane word-major register set (one `__m512i` per state word).
    type Regs = [__m512i; 16];
    /// A word-major 16-lane CV set (8 words × 16 lanes).
    type Cv16 = [[u32; 16]; 8];

    #[inline(always)]
    unsafe fn gv(
        v: &mut Regs,
        a: usize,
        b: usize,
        c: usize,
        d: usize,
        x: __m512i,
        y: __m512i,
    ) {
        let mut va = v[a];
        let mut vb = v[b];
        let mut vc = v[c];
        let mut vd = v[d];
        va = _mm512_add_epi32(va, _mm512_add_epi32(vb, x));
        vd = _mm512_ror_epi32(_mm512_xor_si512(vd, va), 16);
        vc = _mm512_add_epi32(vc, vd);
        vb = _mm512_ror_epi32(_mm512_xor_si512(vb, vc), 12);
        va = _mm512_add_epi32(va, _mm512_add_epi32(vb, y));
        vd = _mm512_ror_epi32(_mm512_xor_si512(vd, va), 8);
        vc = _mm512_add_epi32(vc, vd);
        v[a] = va;
        v[b] = _mm512_ror_epi32(_mm512_xor_si512(vb, vc), 7);
        v[c] = vc;
        v[d] = vd;
    }

    /// Run the 7 BLAKE3 rounds over `v` (state, word-major) and `m`
    /// (message, word-major; per-round indices from `MSG_SCHEDULE`).
    #[inline(always)]
    unsafe fn rounds(v: &mut Regs, m: &Regs) {
        macro_rules! g8 {
            ($s:expr) => {
                gv(v, 0, 4, 8, 12, m[$s[0]], m[$s[1]]);
                gv(v, 1, 5, 9, 13, m[$s[2]], m[$s[3]]);
                gv(v, 2, 6, 10, 14, m[$s[4]], m[$s[5]]);
                gv(v, 3, 7, 11, 15, m[$s[6]], m[$s[7]]);
                gv(v, 0, 5, 10, 15, m[$s[8]], m[$s[9]]);
                gv(v, 1, 6, 11, 12, m[$s[10]], m[$s[11]]);
                gv(v, 2, 7, 8, 13, m[$s[12]], m[$s[13]]);
                gv(v, 3, 4, 9, 14, m[$s[14]], m[$s[15]]);
            };
        }
        const S0: [usize; 16] = MSG_SCHEDULE[0];
        const S1: [usize; 16] = MSG_SCHEDULE[1];
        const S2: [usize; 16] = MSG_SCHEDULE[2];
        const S3: [usize; 16] = MSG_SCHEDULE[3];
        const S4: [usize; 16] = MSG_SCHEDULE[4];
        const S5: [usize; 16] = MSG_SCHEDULE[5];
        const S6: [usize; 16] = MSG_SCHEDULE[6];
        g8!(S0);
        g8!(S1);
        g8!(S2);
        g8!(S3);
        g8!(S4);
        g8!(S5);
        g8!(S6);
    }

    /// One 16-lane compression. `cv`/`out` are word-major CV sets,
    /// `msg` 16 word-major message registers, `counter_lo`/`counter_hi`
    /// per-lane counters (words 12/13). Writes the 8 CV output words.
    ///
    /// # Safety
    /// AVX-512F must be available (caller checks); pointers valid for
    /// 64-byte loads/stores; `msg` must not alias `out`.
    #[target_feature(enable = "avx512f")]
    unsafe fn vcompress16(
        cv: *const [u32; 16],
        msg: *const __m512i,
        counter_lo: *const u32,
        counter_hi: *const u32,
        out: *mut [u32; 16],
        block_len: u32,
        flags: u32,
    ) {
        let mut v: Regs = [
            _mm512_loadu_si512(cv.offset(0) as *const __m512i),
            _mm512_loadu_si512(cv.offset(1) as *const __m512i),
            _mm512_loadu_si512(cv.offset(2) as *const __m512i),
            _mm512_loadu_si512(cv.offset(3) as *const __m512i),
            _mm512_loadu_si512(cv.offset(4) as *const __m512i),
            _mm512_loadu_si512(cv.offset(5) as *const __m512i),
            _mm512_loadu_si512(cv.offset(6) as *const __m512i),
            _mm512_loadu_si512(cv.offset(7) as *const __m512i),
            _mm512_set1_epi32(IV[0] as i32),
            _mm512_set1_epi32(IV[1] as i32),
            _mm512_set1_epi32(IV[2] as i32),
            _mm512_set1_epi32(IV[3] as i32),
            _mm512_loadu_si512(counter_lo as *const __m512i),
            _mm512_loadu_si512(counter_hi as *const __m512i),
            _mm512_set1_epi32(block_len as i32),
            _mm512_set1_epi32(flags as i32),
        ];
        let m: Regs = std::array::from_fn(|i| _mm512_loadu_si512(msg.add(i)));
        rounds(&mut v, &m);
        for w in 0..8 {
            let out_w = _mm512_xor_si512(v[w], v[w + 8]);
            _mm512_storeu_si512(out.offset(w as isize) as *mut __m512i, out_w);
        }
    }

    /// Load 16 message words (word-major) from the 16 message slices at
    /// `offset`; past-the-end lanes/words read as zero (partial blocks).
    fn load_block_words(msgs: &[&[u8]; 16], offset: usize, m: &mut Regs) {
        for w in 0..16 {
            let o = offset + w * 4;
            let mut mw = [0u32; 16];
            for (lane, msg) in msgs.iter().enumerate() {
                if o < msg.len() {
                    let end = (o + 4).min(msg.len());
                    let mut bytes = [0u8; 4];
                    bytes[..end - o].copy_from_slice(&msg[o..end]);
                    mw[lane] = u32::from_le_bytes(bytes);
                }
            }
            // SAFETY: `mw` is 64 bytes, 4-byte aligned.
            m[w] = unsafe { _mm512_loadu_si512(mw.as_ptr() as *const __m512i) };
        }
    }

    /// Hash 16 equal-length messages (standard mode) with the vertical
    /// engine.
    ///
    /// # Safety
    /// AVX-512F must be available; `msgs` must share one length > 0;
    /// writes only into `out`.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn hash_x16(msgs: &[&[u8]; 16], out: &mut [[u8; 32]; 16]) {
        let len = msgs[0].len();
        let iv_cv: Cv16 = IV.map(|w| [w; 16]);
        let zero = [0u32; 16];
        let mut m: Regs = [_mm512_setzero_si512(); 16];
        if len <= 1024 {
            // single chunk per lane, blocks chained per lane
            let mut cv: Cv16 = iv_cv;
            let mut offset = 0usize;
            let mut first = true;
            loop {
                let remaining = len - offset;
                let take = remaining.min(64);
                load_block_words(msgs, offset, &mut m);
                let last = take < 64 || offset + take == len;
                let mut flags = if first { CHUNK_START } else { 0 };
                if last {
                    flags |= CHUNK_END | ROOT;
                }
                let mut new_cv: Cv16 = [[0; 16]; 8];
                vcompress16(
                    cv.as_ptr(),
                    m.as_ptr(),
                    zero.as_ptr(),
                    zero.as_ptr(),
                    new_cv.as_mut_ptr(),
                    take as u32,
                    flags,
                );
                cv = new_cv;
                if last {
                    break;
                }
                offset += take;
                first = false;
            }
            for lane in 0..16 {
                for w in 0..8 {
                    out[lane][w * 4..w * 4 + 4].copy_from_slice(&cv[w][lane].to_le_bytes());
                }
            }
            return;
        }
        // multi-chunk: per-lane chunk CVs, then per-lane trees in lockstep
        let nchunks = len.div_ceil(1024);
        let mut chunk_cvs: Vec<Cv16> = Vec::with_capacity(nchunks);
        for c in 0..nchunks {
            let mut cv: Cv16 = iv_cv;
            let start = c * 1024;
            let chunk_len = (len - start).min(1024);
            let mut offset = 0usize;
            let mut first = true;
            loop {
                let remaining = chunk_len - offset;
                let take = remaining.min(64);
                load_block_words(msgs, start + offset, &mut m);
                let last = take < 64 || offset + take == chunk_len;
                let mut flags = if first { CHUNK_START } else { 0 };
                if last {
                    flags |= CHUNK_END;
                }
                let mut new_cv: Cv16 = [[0; 16]; 8];
                let counters = [c as u32; 16];
                vcompress16(
                    cv.as_ptr(),
                    m.as_ptr(),
                    counters.as_ptr(),
                    zero.as_ptr(),
                    new_cv.as_mut_ptr(),
                    take as u32,
                    flags,
                );
                cv = new_cv;
                if last {
                    break;
                }
                offset += take;
                first = false;
            }
            chunk_cvs.push(cv);
        }
        let root_cv = vmerge_tree(&mut chunk_cvs, true);
        for lane in 0..16 {
            for w in 0..8 {
                out[lane][w * 4..w * 4 + 4].copy_from_slice(&root_cv[w][lane].to_le_bytes());
            }
        }
    }

    /// Merge a list of 16-lane CV sets into one, per the BLAKE3 split
    /// rule applied in lockstep across lanes; the ROOT flag lands on the
    /// topmost parent when `root` is set.
    unsafe fn vmerge_tree(cvs: &mut Vec<Cv16>, root: bool) -> Cv16 {
        if cvs.len() == 1 {
            return cvs.pop().expect("nonempty");
        }
        let left_len = left_subtree_chunks(cvs.len());
        let mut right: Vec<Cv16> = cvs.split_off(left_len);
        let left = vmerge_tree(cvs, false);
        let right = vmerge_tree(&mut right, false);
        vmerge_parent(&left, &right, root)
    }

    /// Parent merge of two 16-lane CV sets (all lanes in lockstep).
    unsafe fn vmerge_parent(left: &Cv16, right: &Cv16, root: bool) -> Cv16 {
        let mut m: Regs = [_mm512_setzero_si512(); 16];
        for w in 0..8 {
            m[w] = _mm512_loadu_si512(left[w].as_ptr() as *const __m512i);
            m[w + 8] = _mm512_loadu_si512(right[w].as_ptr() as *const __m512i);
        }
        let cv: Cv16 = IV.map(|w| [w; 16]);
        let mut out: Cv16 = [[0; 16]; 8];
        let zero = [0u32; 16];
        let flags = if root { PARENT | ROOT } else { PARENT };
        vcompress16(
            cv.as_ptr(),
            m.as_ptr(),
            zero.as_ptr(),
            zero.as_ptr(),
            out.as_mut_ptr(),
            64,
            flags,
        );
        out
    }

    /// `steps` WOTS+C chain steps across 16 lanes, register-resident.
    ///
    /// # Safety
    /// AVX-512F must be available.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn step_wots_x16(lanes: &mut WotsLanesX16, steps: usize) {
        // message block: [0u8;44] || val[16] || pos_le[4] — words 11..14
        // are the chain value, word 15 the position; words 0..10 are zero.
        let mut m: Regs = [_mm512_setzero_si512(); 16];
        for w in 0..4 {
            m[11 + w] = _mm512_loadu_si512(lanes.val[w].as_ptr() as *const __m512i);
        }
        m[15] = _mm512_loadu_si512(lanes.pos.as_ptr() as *const __m512i);
        let zero = [0u32; 16];
        let flags = CHUNK_START | CHUNK_END | KEYED_HASH | ROOT;
        let mut cv: Cv16 = [[0; 16]; 8];
        for w in 0..8 {
            cv[w] = lanes.key[w];
        }
        let mut new_cv: Cv16 = [[0; 16]; 8];
        let one = _mm512_set1_epi32(1);
        for _ in 0..steps {
            vcompress16(
                cv.as_ptr(),
                m.as_ptr(),
                zero.as_ptr(),
                zero.as_ptr(),
                new_cv.as_mut_ptr(),
                64,
                flags,
            );
            // val := CV words 0..3; pos += 1; keys unchanged
            for w in 0..4 {
                lanes.val[w] = new_cv[w];
                m[11 + w] = _mm512_loadu_si512(lanes.val[w].as_ptr() as *const __m512i);
            }
            m[15] = _mm512_add_epi32(m[15], one);
            // NB: each step is an *independent* 64-byte keyed message — the
            // CV stays the per-lane key; only the message (val, pos) chains.
        }
        let mut pos_words = [0u32; 16];
        _mm512_storeu_si512(pos_words.as_mut_ptr() as *mut __m512i, m[15]);
        lanes.pos = pos_words;
    }

    /// Derive the 16 per-chain keys for one (label, counter) prefix.
    ///
    /// # Safety
    /// AVX-512F must be available.
    #[target_feature(enable = "avx512f")]
    pub(super) unsafe fn derive_chain_keys_x16(
        prefix: &[u32; 6],
        out_keys: &mut [[u32; 16]; 8],
    ) {
        // message: prefix words 0..5 (identical across lanes), word 6 =
        // lane index, words 7..16 zero; 25-byte block, root single block.
        let mut m: Regs = [_mm512_setzero_si512(); 16];
        for w in 0..6 {
            m[w] = _mm512_set1_epi32(prefix[w] as i32);
        }
        let lane_words: [u32; 16] = std::array::from_fn(|lane| lane as u32);
        m[6] = _mm512_loadu_si512(lane_words.as_ptr() as *const __m512i);
        let cv: Cv16 = IV.map(|w| [w; 16]);
        let mut out: Cv16 = [[0; 16]; 8];
        let zero = [0u32; 16];
        vcompress16(
            cv.as_ptr(),
            m.as_ptr(),
            zero.as_ptr(),
            zero.as_ptr(),
            out.as_mut_ptr(),
            25,
            CHUNK_START | CHUNK_END | ROOT,
        );
        *out_keys = out;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn official_input(len: usize) -> Vec<u8> {
        (0..len).map(|i| (i % 251) as u8).collect()
    }

    #[test]
    fn msg_schedule_tables_are_permutation_powers() {
        let mut t = std::array::from_fn::<usize, 16, _>(|i| i);
        for r in 0..7 {
            assert_eq!(MSG_SCHEDULE[r], t, "round {r}");
            t = std::array::from_fn(|i| t[MSG_PERMUTATION[i]]);
        }
    }

    #[test]
    fn official_vectors() {
        let real: [(usize, [u8; 32]); 3] = [
            (
                16384,
                [
                    0xf8, 0x75, 0xd6, 0x64, 0x6d, 0xe2, 0x89, 0x85, 0x64, 0x6f, 0x34, 0xee, 0x13,
                    0xbe, 0x9a, 0x57, 0x6f, 0xd5, 0x15, 0xf7, 0x6b, 0x5b, 0x0a, 0x26, 0xbb, 0x32,
                    0x47, 0x35, 0x04, 0x1d, 0xdd, 0xe4,
                ],
            ),
            (
                31744,
                [
                    0x62, 0xb6, 0x96, 0x0e, 0x1a, 0x44, 0xbc, 0xc1, 0xeb, 0x1a, 0x61, 0x1a, 0x8d,
                    0x62, 0x35, 0xb6, 0xb4, 0xb7, 0x8f, 0x32, 0xe7, 0xab, 0xc4, 0xfb, 0x4c, 0x6c,
                    0xdc, 0xce, 0x94, 0x89, 0x5c, 0x47,
                ],
            ),
            (
                102400,
                [
                    0xbc, 0x3e, 0x3d, 0x41, 0xa1, 0x14, 0x6b, 0x06, 0x9a, 0xbf, 0xfa, 0xd3, 0xc0,
                    0xd4, 0x48, 0x60, 0xcf, 0x66, 0x43, 0x90, 0xaf, 0xce, 0x4d, 0x96, 0x61, 0xf7,
                    0x90, 0x2e, 0x79, 0x43, 0xe0, 0x85,
                ],
            ),
        ];
        for (len, expected) in real {
            assert_eq!(hash(&official_input(len)), expected, "len {len}");
        }
        let expected_hello = [
            0xd7, 0x49, 0x81, 0xef, 0xa7, 0x0a, 0x0c, 0x88, 0x0b, 0x8d, 0x8c, 0x19, 0x85, 0xd0,
            0x75, 0xdb, 0xcb, 0xf6, 0x79, 0xb9, 0x9a, 0x5f, 0x99, 0x14, 0xe5, 0xaa, 0xf9, 0x6b,
            0x83, 0x1a, 0x9e, 0x24,
        ];
        assert_eq!(hash(b"hello world"), expected_hello);
    }

    fn xorshift_payload(len: usize, seed: u64) -> Vec<u8> {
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
    fn split_rule_matches_chunk_counts() {
        assert_eq!(left_subtree_chunks(2), 1);
        assert_eq!(left_subtree_chunks(3), 2);
        assert_eq!(left_subtree_chunks(4), 2);
        assert_eq!(left_subtree_chunks(5), 4);
        assert_eq!(left_subtree_chunks(6), 4);
        assert_eq!(left_subtree_chunks(16), 8);
        assert_eq!(left_subtree_chunks(48), 32);
        assert_eq!(left_subtree_chunks(131), 128);
    }

    #[test]
    fn hash_length_sweep() {
        for len in [
            0usize, 1, 2, 63, 64, 65, 127, 128, 129, 255, 256, 511, 512, 1023, 1024, 1025, 2048,
            4097, 5000, 16384, 32768, 65537, 131072,
        ] {
            let msg = xorshift_payload(len, 0x9E37_79B9_7F4A_7C15);
            assert_eq!(hash(&msg), hash(&msg.clone()), "deterministic len {len}");
        }
    }

    #[test]
    fn keyed_hash_differs_from_hash_and_is_stable() {
        let key = [7u8; 32];
        let msg = b"some message";
        let a = keyed_hash(&key, msg);
        assert_ne!(a, hash(msg));
        assert_eq!(a, keyed_hash(&key, msg));
        let key2 = [8u8; 32];
        assert_ne!(a, keyed_hash(&key2, msg));
    }

    #[test]
    fn derive_key_is_deterministic_and_context_bound() {
        let a = derive_key("zoda-context", b"material");
        let b = derive_key("zoda-context", b"material");
        let c = derive_key("other-context", b"material");
        let d = derive_key("zoda-context", b"material2");
        assert_eq!(a, b);
        assert_ne!(a, c);
        assert_ne!(a, d);
    }

    #[test]
    fn hash_x16_matches_scalar_on_all_shapes() {
        for len in [
            1usize, 7, 25, 36, 64, 88, 130, 257, 512, 1024, 1025, 2048, 5000, 8768, 16384,
            65536,
        ] {
            let msgs: Vec<Vec<u8>> = (0..16)
                .map(|i| xorshift_payload(len, 0xABCD_EF01 + i as u64))
                .collect();
            let refs: [&[u8]; 16] = std::array::from_fn(|i| msgs[i].as_slice());
            assert_eq!(hash_x16(refs), hash_x16_scalar(&refs), "len {len}");
        }
    }

    #[test]
    fn hash_x16_unequal_lengths_fall_back_safely() {
        let msgs: Vec<Vec<u8>> = (0..16)
            .map(|i| xorshift_payload(64 + i, i as u64))
            .collect();
        let refs: [&[u8]; 16] = std::array::from_fn(|i| msgs[i].as_slice());
        let got = hash_x16(refs);
        for i in 0..16 {
            assert_eq!(got[i], hash(msgs[i].as_slice()));
        }
    }

    #[test]
    fn step_chain_single_matches_keyed_hash() {
        let key = [0x33u8; 32];
        let mut buf = [0u8; 64];
        buf[44..60].copy_from_slice(&[0x42u8; 16]);
        buf[60..64].copy_from_slice(&7u32.to_le_bytes());
        let mut b1 = buf;
        step_chain_single(&key, &mut b1, 1);
        let mut expected_block = [0u8; 64];
        expected_block[44..60].copy_from_slice(&[0x42u8; 16]);
        expected_block[60..64].copy_from_slice(&7u32.to_le_bytes());
        let digest = keyed_hash(&key, &expected_block);
        assert_eq!(&b1[44..60], &digest[..16]);
        let mut b2 = buf;
        step_chain_single(&key, &mut b2, 200);
        let mut b3 = buf;
        for _ in 0..200 {
            step_chain_single(&key, &mut b3, 1);
        }
        assert_eq!(b2, b3);
    }

    #[test]
    fn step_wots_x16_matches_scalar_per_lane() {
        let label = [0x37u8; 16];
        let counter = 0x0102_0304_0506_0708u64;
        let prefix = [
            u32::from_le_bytes(label[0..4].try_into().unwrap()),
            u32::from_le_bytes(label[4..8].try_into().unwrap()),
            u32::from_le_bytes(label[8..12].try_into().unwrap()),
            u32::from_le_bytes(label[12..16].try_into().unwrap()),
            counter as u32,
            (counter >> 32) as u32,
        ];
        let mut lanes = WotsLanesX16::default();
        derive_chain_keys_x16(&prefix, &mut lanes.key);

        for lane in 0..16 {
            let mut k_in = [0u8; 25];
            k_in[0..16].copy_from_slice(&label);
            k_in[16..24].copy_from_slice(&counter.to_le_bytes());
            k_in[24] = lane as u8;
            let k_ref = hash(&k_in);
            let mut k_got = [0u8; 32];
            for w in 0..8 {
                k_got[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
            }
            assert_eq!(k_got, k_ref, "chain key lane {lane}");
        }

        for lane in 0..16 {
            let val = [(lane as u8).wrapping_mul(29).wrapping_add(7); 16];
            for w in 0..4 {
                lanes.val[w][lane] =
                    u32::from_le_bytes(val[w * 4..w * 4 + 4].try_into().unwrap());
            }
            lanes.pos[lane] = 5 + lane as u32;
        }

        let mut expected = [[0u8; 16]; 16];
        for lane in 0..16 {
            let mut k_got = [0u8; 32];
            for w in 0..8 {
                k_got[w * 4..w * 4 + 4].copy_from_slice(&lanes.key[w][lane].to_le_bytes());
            }
            let val = [(lane as u8).wrapping_mul(29).wrapping_add(7); 16];
            let mut buf = [0u8; 64];
            buf[44..60].copy_from_slice(&val);
            buf[60..64].copy_from_slice(&(5 + lane as u32).to_le_bytes());
            step_chain_single(&k_got, &mut buf, 127);
            expected[lane].copy_from_slice(&buf[44..60]);
        }

        step_wots_x16(&mut lanes, 127);
        for lane in 0..16 {
            let mut got = [0u8; 16];
            for w in 0..4 {
                got[w * 4..w * 4 + 4].copy_from_slice(&lanes.val[w][lane].to_le_bytes());
            }
            assert_eq!(got, expected[lane], "lane {lane}");
            assert_eq!(lanes.pos[lane], 5 + lane as u32 + 127);
        }
    }

    #[test]
    fn kernel_name_is_reported() {
        assert!(kernel_name() == "avx512f" || kernel_name() == "scalar");
    }
}

