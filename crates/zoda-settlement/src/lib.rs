//! # zoda-settlement — RS erasure-coded settlement DA
//!
//! The layer that breaks the L1 blob capacity bottleneck for the
//! ethrex + perp-options-clob settlement path.
//!
//! ## Architecture
//!
//! ```text
//! settlement batch ──pack 31/32──► k data shards ──Cauchy RS──► n shards
//!                                        │ (AVX-512 16-lane GF(2^31-1))
//!                          Merkle root over shard digests ──► L1 (amortized)
//!                                        │
//!            shard i ──ML-KEM-768+ChaCha20-Poly1305──► custodian i
//!                                        │
//!            custodian i ──ML-DSA-65 custody attestation──► quorum proof
//!                                        │
//!            any k shards + RS decode ──► original batch (recovery)
//!            long-term anchor: SLH-DSA-128s signature over the root
//! ```
//!
//! ## Modules
//! - [`field`] — `GF(2^31-1)` arithmetic (Mersenne-31)
//! - [`avx512`] — 16-lane AVX-512F kernels, runtime-dispatched
//! - [`rs`] — systematic Cauchy Reed-Solomon, MDS, any-k-of-n recovery
//! - [`pipeline`] — bytes ⇄ shards ⇄ sealed shards ⇄ certificates
//! - [`parallel`] — the committee round fanned out across cores
//! - [`anchor`] — L1 anchor cadence: root amortization over windows
//! - [`node`] — the settlement loop wiring it all into the batch cadence
//! - [`sampling`] — tensor-code DAS sampling for light clients
//!
//! ## Security posture
//! Every cryptographic primitive comes from [`zoda_stdpq`] — standardized
//! (FIPS 203/204/205, RFC 8439) audited RustCrypto implementations. The
//! erasure code itself is pure arithmetic (no crypto assumptions beyond
//! Merkle/SHA-256, already in `zoda-math`).

pub mod anchor;
pub mod avx512;
pub mod field;
pub mod fibre;
pub mod net;
pub mod node;
pub mod parallel;
pub mod pipeline;
pub mod rs;
pub mod sampling;

pub use fibre::{publish, FibreSampler};

pub use anchor::{
    AnchorScheme, BatchCommitment, L1Anchor, AnchorLedger, DEFAULT_ANCHOR_CADENCE,
    ANCHOR_DOMAIN, SLH_DSA_128S_SIG_LEN, WOTS_C_AUTH_LEN, verify_chain,
};
pub use node::{
    run_settlement_loop, LoopOutcome, LoopSummary, LoopTimings, SamplingSummary,
    SettlementLoop, SettlementLoopConfig, TensorSamplingConfig,
};
pub use parallel::{
    collect_certificates_parallel, distribute_parallel, effective_threads,
    open_all_parallel,
};
pub use pipeline::{
    collect_certificates, distribute, shard_digest, verify_availability, Custodian,
    Distribution, SettlementBatch, ShardedBatch,
};
pub use rs::RsConfig;
pub use sampling::{
    grid_shape_for, tensor_encode_chunks, verify_served_line, BYTES_PER_ELEMENT,
    CustodyOracle, TensorGrid,
};

/// Which SIMD kernel the platform dispatched to (for benchmark output).
pub fn active_kernel() -> &'static str {
    avx512::kernel_name()
}
