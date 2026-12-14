//! # zoda-wots — WOTS+C hash-chain signatures over vectorized BLAKE3
//!
//! The **hash-based successor candidate to SLH-DSA** on the zoda roadmap,
//! ported from the technique inventory of
//! `commonwarexyz/monorepo` PR #6086 (`cl/examples-evm-wots-c-blake3`,
//! commit a88a3e16) and the venue's reference implementation
//! (`perp-options-clob/crates/pq-sig`, which it matches wire-for-wire).
//!
//! ## Scheme (as measured in that PR: 478.8k–534.8k TPS class)
//!
//! * **Stateful hash chains**: 16 independent chains per counter, each up
//!   to 255 keyed-BLAKE3 step compressions; the public key state `K_c`
//!   commits to the 16 chain *ends*, a signature reveals the 16 chain
//!   values at message-determined positions, and acceptance advances the
//!   verifier to the committed `K_{c+1}`.
//! * **WOTS+C checksum**: the signer grinds a salt until the 16 message
//!   digest bytes sum to exactly [`TARGET_SUM`] = 2,585 (above the 2,040
//!   midpoint), so the *verifier* walks only
//!   `16 × 255 − 2,585 = 1,495` steps — 27% cheaper at unchanged
//!   2^-128 forgery security.
//! * **Keyed BLAKE3**: every step is one 64-byte keyed compression; the
//!   `blake3` crate dispatches its AVX-512 16-lane (and AVX2/NEON)
//!   implementations at runtime, which is exactly the vectorization the
//!   PR credits for its throughput.
//! * **Wire sizes**: signature 272 B, steady-state auth 288 B (16 B
//!   next-key-hash + 272 B signature) — versus 7,856 B for
//!   SLH-DSA-128s and ~3,302 B for ML-DSA-65.
//!
//! ## Why it is the anchor successor candidate
//!
//! | | SLH-DSA-SHA2-128s (today) | WOTS+C (this crate) |
//! |---|---|---|
//! | Security | hash-only, stateless | hash-only, **stateful** |
//! | Signature | 7,856 B | **288 B** (27× smaller) |
//! | Sign | ~ms (few) | ~2,585 + grinding hashes |
//! | Verify | ~ms | 1,495 step hashes (fast) |
//! | Key rollover | none (stateless) | one-time per counter |
//!
//! For the L1 anchor cadence the amortization math improves by the same
//! 27×: an anchor's wire size is dominated by its long-term signature,
//! so SLH-DSA's 7,856 B signature amortizes to ~124 B/batch at cadence
//! 64, while WOTS+C would amortize to ~5 B/batch — at the cost of
//! managing signer state (the anchor signer must never reuse a counter).
//!
//! **State safety is the caveat**: one counter, one signature. The
//! settlement loop uses at most one anchor signature per window, and the
//! counter advances monotonically with the window — the rollover is
//! exactly the ledger's `height`.

pub use wots::{
    Account, HashChainAuth, HashChainSig, VerifyItem, AUTH_SIZE, CHAINS, DIGEST_LEN,
    SIG_SIZE, STEPS, TARGET_SUM, verify_one,
};

mod wots;
