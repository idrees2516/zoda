# Hash-based zkVM roadmap — magnetar + lambda_vm evaluation, binary-jolt as the destination

The end state of the project's post-quantum roadmap: settlement compute
verified by zkVMs whose security rests only on hashes, matching the
hash-based signature posture of the DA layer. Two codebases were
evaluated in depth (cloned under `/home/z/my-project/`) and a third,
**binary-jolt** (the `magnetar-flock` lineage of
idrees2516/binary-jolt), is now the **declared destination vehicle**,
integrated at the venue settlement layer through the `poc-zkprov` crate
(`perp-options-clob/crates/zkprov`):

- **The deep integration**: a no_std RISC-V guest recomputes the zoda
  **anchor-chain fold** `c_i = H(prev_chain ‖ w_i ‖ height ‖ count)`
  in-RISC-V; Binary Jolt (WHIR hash-based commitment over F(2^128),
  SHA3-256 Fiat–Shamir only) proves the fold; the venue's native
  SHA-256 oracle cross-checks the guest's chain tip against the anchors
  the real settlement driver emits. Proof + verification run
  end-to-end; see `poc-zkprov`'s integration test.

## magnetar (idrees2516/magnetar) — our post-quantum RV64I zkVM

A complete Rust implementation of eprint 2026-2423 ("Magnetar:
High-speed post-quantum RV64 zkVM from standard hashes"). 13 crates,
~53k LOC.

- **Crypto foundations**: SHA3-256 Fiat–Shamir + BLAKE3 Merkle
  commitments over the GF(2^128) characteristic-two tower — sum-check
  family (Virtual Spartan, BinaryTwist/BinaryShout memory arguments,
  MosaicPCS with FRI-style fold + ring switching). No curves, no
  lattices, no trusted setup, fold chain inside the *unique*-decoding
  radius (no conjectured proximity gaps) — the same security posture as
  the DA stack's hash-only rule.
- **Status (docs/STATUS.md, honest accounting)**: Construction-3
  implemented end-to-end (all 7 steps) with the RV64I decoder, dual SIMD
  R1CS circuit, cross-step constraints, tree-IVC with a streaming
  parallel prover, ZK masking partially wired. 152 tests. Remaining:
  verifier-guest wrap circuit (SHA3/BLAKE3 in-circuit), recursion,
  GPU (Phase-1 bitsum core only), ELF loader, production parameters.
- **Measured** (docs/BENCHMARKS.md): erc20-mixed-block @2^12: 367 ms
  prove / 14.4 ms verify / 473.9 KiB; streaming tree-IVC ladder
  17,153 cycles/s at 2^16 on 4 vCPU; pooled 5×4-vCPU: 6,005 tx/s;
  Mikros PLONK 418K gates/s ≈ 108% of the paper's per-core rate.
  AVX-512/VPCLMULQDQ kernels throughout (478 intrinsic sites; the
  same kernel-technology lineage as the PR #6086 inventory).
- **Role here**: the long-term settlement-compute prover — the "own
  hash-based zkVM" rung. Its tree-IVC + claim batching is the natural
  recursive accumulator to sit on top of the anchor chain.

## lambda_vm (yetanotherco/lambda_vm) — the production-shaped reference

By yetanotherco with Lambdaclass + 3MI Labs. ~522k LOC.

- **Crypto foundations**: BLAKE3-WHIR base over Goldilocks + two
  BLAKE3 recursion levels ("Lambda Field Machine" — the SP1 v4-style
  fixed field-native verifier machine) with LogUp bus linking; RV64IM
  executor with Keccak/EVM precompile coprocessors. Hash-based and
  transparent, but the WHIR soundness leans on RS proximity bounds at
  the Johnson radius (their docs honestly note the fully-peer-reviewed
  bound would be ~87 bits at the same parameters).
- **Measured**: ethrex Ethereum-block benchmarks — empty block 11.5 s
  prove; 1 ETH-transfer tx 47.3 s (older ethrex pin, order-of-magnitude);
  compressed proofs ~429→266 KB median on mainnet blocks; CUDA proving
  implemented (SASS-compiled kernels); cluster proving exists.
- **Caveat**: "under active development — do not use in production."
  No AVX-512 host kernels (acceleration is CUDA-side; Goldilocks scalar
  asm).

## Where they sit on our roadmap

| horizon | milestone | vehicle |
|---|---|---|
| now | WOTS+C auth (288 B, 1.18 ms sign) | `zoda-wots` — done |
| now | RS settlement DA + anchors + DAS sampling | `zoda-settlement` — done |
| done | BLAKE3 16-way in `zoda-math` (PR #6086 family) | zoda-math — done |
| now | **binary-jolt proofs of the anchor-chain fold at the venue** | `poc-zkprov` — done (this phase) |
| next | binary-jolt continuations over the whole window (chunk proofs per anchor) | the guest + `binary-jolt-recursion` |
| later | the flock batch-Boolean queue + the Guan IVC/PCD composition as the recursive accumulator over the anchor chain | the `magnetar-flock` lanes |
| end | binary-jolt full RV64I proving of the settlement compute — the hash-only end state, magnetar's technology lineage | our repo |

Both zkVMs are hash-based and transparent, so neither breaks the
hash-signature-first posture; magnetar is the paper-faithful PQ core
(kernel-technology donor + the technology lineage binary-jolt builds
on), lambda_vm was the production-shaped pilot vehicle, and binary-jolt
is the destination: RV64I(+M/Zicclsm/Zbc/Xkeccak/Xgf128/Xbigint) with
one cycle per instruction, WHIR commitments, continuations, and the
flock/guan PCD lanes. The DA-side work (committee parallelization,
anchor amortization, DAS sampling) is the substrate it settles onto:
batch commitments in the anchor chain, availability verified by sampling,
compute verified by the zkVM.
