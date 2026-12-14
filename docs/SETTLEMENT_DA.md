# zoda-settlement — RS erasure-coded settlement DA

## The problem it solves

Ethereum L1 blob space is a shared, capped resource (~6–14 blobs × 128 KiB
per 12 s slot ≈ 64–150 KB/s aggregate for *all* rollups). A venue settling
at high frequency saturates it: posting full settlement batches as blobs is
the throughput ceiling. This crate breaks the ceiling by demoting L1 to a
*root cache* and putting payload data on an erasure-coded committee.

## Architecture (v1.6.0 — the full node settlement loop)

```
node settlement window (every N L2 blocks)
        │
        ▼
SettlementLoop::settle_payload                    [zoda-settlement::node]
        │
        ├─ 1. RS encode (AVX-512 16-lane GF(2^31-1))            ~2 ms @128 KiB
        │
        ├─ 2. parallel committee round                 [::parallel]
        │      32× ML-KEM-768 seal ∥ 32× open ∥ 32× ML-DSA-65 attest
        │      std::thread::scope, one custodian per core
        │      1 thread: 22.9 ms → 4 threads: 9.3 ms (measured, EPYC)
        │      16 cores (extrapolated): ~2–4 ms class
        │
        ├─ 3. quorum: ≥ threshold distinct custody attestations
        │
        ├─ 4. AnchorLedger::push                        [::anchor]
        │      one SLH-DSA-128s L1 anchor per 64 batches (root amortization)
        │      ~124 B/batch amortized vs 131,072 B raw blob (1,053×)
        │
        └─ 5. (optional) tensor-code DAS sampling       [::sampling]
               light clients verify availability by sampling the ZODA
               tensor grid instead of trusting the committee
```

Recovery remains any-k-of-n: gather `k` shard bodies from custodians (each
checked against the shard Merkle root), RS decode, byte-exact payload.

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
4. **Parallel parity** and **parallel committee**: the seal/attest
   operations of the committee round are independent per custodian and fan
   out across cores via `std::thread::scope` (no thread pool, no deps,
   deterministic shard-order results).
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
7. **L1 anchor cadence** ([`anchor`]): batches accumulate in a window;
   when the window fills (cadence, default 64), the ledger emits one
   `L1Anchor` = `{chain_hash, window_root, height, count, SLH-DSA sig}`.
   Each anchor commits to the previous anchor's chain hash, so the whole
   settlement history is tamper-evident from genesis; one 7,856-byte
   signature amortizes over 64 batches → 124 B of L1 data per batch.
8. **Two availability models**: committee quorum (attestations) *and*
   tensor-code DAS sampling ([`sampling`]) — payloads are packed into ZODA
   grids (8 bytes per field element) so any light client can verify by
   drawing Merkle-attested rows/columns until the exact rectangle-escape
   probability ≤ target (2^-40 default), without committee trust.

## The node settlement loop (`node.rs`)

`SettlementLoop` is what an ethrex/perp-options-clob node runs alongside
block production. Configuration: RS shape, committee size, quorum
threshold, anchor cadence, worker threads, optional sampling shape.

Per batch it returns a `LoopOutcome` with per-phase timings
(`encode/seal/open/attest/quorum/anchor/sampling` µs), the quorum signer
count, and the amortized L1 footprint. `run_settlement_loop` drives a
batch stream and aggregates a `LoopSummary` (batches/s, bytes/s, anchor
count, mean per-phase timings, worst-case posting latency).

The venue wiring: `perp-options-clob/crates/settlement/src/driver.rs`
(`DaDriver`) — each settlement window calls `DaDriver::advance(batch)`,
which posts through the parallel committee and feeds the anchor ledger;
`DaDriver::verify_by_sampling` is the light-client path.

## Integration

- `zoda` facade: `zoda::settlement`, `zoda::stdpq`.
- perp-options-clob: `poc-settlement` crate, feature `zoda-da` (default
  on) — `settlement::da::{DaConfig, DaPosting}` posts/recovers settlement
  batches through the committee path; `settlement::driver::DaDriver` is
  the node-loop wiring; the L1 blob queue carries amortized anchors only.

## Benchmarks

### InstaBox 4-vCPU EPYC (AVX-512), zoda-bench `settle-loop`/`settlement`

Committee round (32 custodians, k=16, n=32, 128 KiB shards:
seal+open+attest+quorum):

| threads | round time | vs 1 thread |
|---|---|---|
| 1 | 22.9 ms | 1.0× |
| 2 | 12.0 ms | 1.9× |
| 4 | 9.3 ms | 2.5× |
| 8 (oversubscribed) | 9.5 ms | — |
| 16 (oversubscribed) | 8.3 ms | — |

The round is bounded below by the longest single ML-DSA-65 attestation
(891 µs) plus scheduling; on 16 cores the expected class is ~2–4 ms —
the "54 ms → 4 ms" committee amortization at the production shape.

Settlement loop (128 KiB payload per batch, 32 custodians, cadence 64):

| configuration | batches/s | MB/s | mean PQ round | amortized L1 |
|---|---|---|---|---|
| sequential committee | 30.0 | 3.93 | 23.0 ms/batch | 124 B/batch |
| parallel committee (4 cores) | 54.3 | 7.12 | 8.1 ms/batch | 124 B/batch |
| + tensor DAS sampling | 7.8 | 1.00 | 8.1 ms + 110.3 ms sampling | 124 B/batch |

Worst-case posting latency 261–274 ms = the one-in-64 batch that carries
the SLH-DSA anchor signature (245 ms), amortized to 3.8 ms/batch.

Primitive timings (same host): RS encode k16/n32 256 KiB 3.98 ms
(65.9 MB/s data); RS decode 291 MB/s data; ML-DSA-65 sign 891 µs /
verify 132 µs; ML-KEM-768+ChaCha20-Poly1305 seal of a 128 KiB shard
120 µs; SLH-DSA-128s sign 245 ms / verify 263 µs.

### 2-core sandbox VM, AVX-512F (v1.5.0 reference)

| operation | throughput |
|---|---|
| 16-lane `madd` kernel, 4 MiB | 457 µs (2.2× scalar) |
| RS encode k=16 n=32, 256 KiB | 54 MB/s data / 108 MB/s encoded |
| RS decode k=16 n=32, 256 KiB | 241 MB/s data |
| ML-DSA-65 sign / verify | 125 µs / 112 µs |
| ML-KEM-768 + ChaCha20-Poly1305 seal 128 KiB | 124 µs |
| SLH-DSA-128s sign / verify anchor | ~200 ms / 167 µs |

## Security notes

- Decapsulation failure in ML-KEM is implicit-rejection; the KDF then
  diverges and the AEAD tag fails closed (`seal::open` returns
  `Authentication`).
- Custody attestations are domain-separated (`ZODA_DA_DOMAIN ||
  "custody-attest/v1"`) and canonically encoded (112-byte fixed layout)
  so signatures are unambiguous.
- Anchors are domain-separated (`"l1-anchor/v1"`) and chain
  `sha256(prev_chain ‖ window_root ‖ height ‖ count)`; verification
  recomputes the chain hash and checks the SLH-DSA signature.
- The erasure code is arithmetic only; its Merkle/SHA-256 layer is the
  same `zoda-math` code validated by the 320 EIP-4844/7594 spec vectors.
