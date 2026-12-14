# zoda-settlement — RS erasure-coded settlement DA

## The problem it solves

Ethereum L1 blob space is a shared, capped resource (~6–14 blobs × 128 KiB
per 12 s slot ≈ 64–150 KB/s aggregate for *all* rollups). A venue settling
at high frequency saturates it: posting full settlement batches as blobs is
the throughput ceiling. This crate breaks the ceiling by demoting L1 to a
*root cache* and putting payload data on an erasure-coded committee.

## Architecture

```
settlement batch ──pack 30/32──► k data shards ──Cauchy RS──► n shards
                                      │ (AVX-512 16-lane GF(2^31-1))
                    Merkle root over shard digests ──► L1 (amortized)
                                      │
       shard i ──ML-KEM-768 + ChaCha20-Poly1305──► custodian i
                                      │
       custodian i ──ML-DSA-65 custody attestation──► availability quorum
                                      │
       any k shards + RS decode ──► original batch (recovery)
       long-term anchor: SLH-DSA-128s signature over the root
```

## Key design decisions

1. **Field `GF(2^31-1)`** (Mersenne-31): one element per 32-bit AVX-512
   lane; reduction after `vpmuludq` is shifts/masks/conditional-subtracts —
   16 elements per register, baseline AVX-512F only, runtime dispatch
   (`scalar` fallback otherwise).
2. **Systematic Cauchy RS**: `[I ; C]` generator with Cauchy parity rows is
   MDS — *any* k of n shards reconstruct, for every erasure pattern (plain
   Vandermonde extensions are not MDS).
3. **30-bit packing** (not 31): a 31-bit chunk can equal `2^31-1 = P`
   itself, which is not a canonical field element and silently corrupts
   under erasure arithmetic. 30-bit chunks are always `< 2^30 < P`.
4. **Parallel parity**: parity rows are computed on disjoint outputs via
   scoped threads; encodes scale with cores.
5. **Standardized PQ only**: custody identities are ML-DSA-65 (FIPS 204),
   shard transport is ML-KEM-768 (FIPS 203) + ChaCha20-Poly1305
   (RFC 8439) via SHAKE256 KDF (FIPS 202), long-term anchors are
   SLH-DSA-128s (FIPS 205) — all from the audited RustCrypto crates
   (`ml-dsa`, `ml-kem`, `slh-dsa`, `chacha20poly1305`, `sha3`). The lattice
   commitment in `zoda-pq` remains a *commitment scheme*, never used for
   channel security.
6. **Availability certificates**: ≥ threshold distinct custodian
   ML-DSA attestations over a canonical `(batch_id, merkle_root, shard,
   k, n)` transcript form a quorum proof — the committee analogue of
   tensor-code sampling in `zoda-das`.

## Integration

- `zoda` facade: `zoda::settlement`, `zoda::stdpq`.
- perp-options-clob: `poc-settlement` crate, feature `zoda-da` (default
  on) — `settlement::da::{DaConfig, DaPosting}` posts/recover settlement
  batches through the committee path; the L1 blob queue carries Merkle
  roots only.

## Benchmarks (2-core sandbox VM, AVX-512F)

| operation | throughput |
|---|---|
| 16-lane `madd` kernel, 4 MiB | 457 µs (2.2× scalar) |
| RS encode k=16 n=32, 256 KiB | 54 MB/s data / 108 MB/s encoded |
| RS decode k=16 n=32, 256 KiB | 241 MB/s data |
| ML-DSA-65 sign / verify | 125 µs / 112 µs |
| ML-KEM-768 + ChaCha20-Poly1305 seal 128 KiB | 124 µs |
| SLH-DSA-128s sign / verify anchor | ~200 ms / 167 µs |

Committee round (32 custodians, k=16, n=32): 256 KiB end-to-end
(seal+open+attest+quorum+recover) ≈ 54 ms single-threaded.
