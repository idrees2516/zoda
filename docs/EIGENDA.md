# EigenDA integration — the scale-out tier evaluation

## Position in the stack

The settlement DA tiers as designed in the DA research report:

| tier | role | status |
|---|---|---|
| L1 blob queue | root/anchor cache only | replaced by [`anchor`](../crates/zoda-settlement) amortization — 124 B/batch |
| Custodian committee (zoda-settlement) | primary payload store, k-of-n RS shards | implemented, benchmarked |
| EigenDA | **scale-out tier** — third-party dispersal when the committee tier must burst beyond its capacity | evaluated here |
| Light-client sampling | verification | [`sampling`](../crates/zoda-settlement) (tensor DAS) + EIP-7594 cell DAS (`zoda-das`) |

## Why EigenDA for the scale-out tier

1. **Native EIP-4844 shape.** EigenDA disperses *blob transactions* with
   KZG commitments — the exact wire format `zoda-ethrex` already speaks:
   `BlobTransactionSidecar` (blobs + 48-byte KZG commitments/proofs +
   versioned hashes), built and batch-validated by `zoda-kzg::eip4844`
   (`verify_blob_kzg_proof` / `_batch`). The scale-out path reuses the
   same sidecar builder that ethrex's block import path consumes — a
   settlement batch destined for EigenDA is `to_data_column_sidecars`
   (EIP-7594 cells) or a plain EIP-4844 blob, no new encoding.
2. **Throughput class.** EigenDA V2 targets ~100 MB/s write throughput
   with horizontal rollup scaling (per the DA research report's
   verified figures: EigenDA V2 100 MB/s, 2× the rollup's own L2
   throughput by design). Our measured committee-tier ceiling is 7.12
   MB/s on a 4-vCPU box — the dispersal tier exists for burst scale,
   not for the baseline cadence.
3. **Reconstruction stays ours.** EigenDA returns KZG commitments; the
   settlement layer's Merkle roots over RS shards remain the anchor
   source of truth. EigenDA is a *transport*, it does not replace the
   custody quorum or the anchor chain.
4. **Fits the existing config surface.** `config/eigenda/mainnet.toml`
   (from v1.4.0's EigenDA mainnet pipeline: disperser/relay endpoints,
   confirmation depth) — the operational shape is already provisioned.

## Integration design (the evaluated wiring)

```
settlement batch
   │  RS k-of-n shards (zoda-settlement)          ── committee tier
   ├── ALSO: BlobTransactionSidecar (zoda-ethrex)  ── scale-out tier
   │        blob_to_kzg_commitment (zoda-kzg SRS)
   │        → EigenDA disperser (disperse_blob tx, EIP-4844 shape)
   │        ← (batch_metadata_hash, KZG commitment, dispersion height)
   │
   └── anchor ledger unchanged: L1 anchor binds the batch Merkle root
        (EigenDA's KZG commitment is recorded in the batch commitment
        as an optional secondary locator)
```

Verification of EigenDA-served blobs uses `zoda-kzg::eip4844::verify_blob_kzg_proof`
against the trusted setup already shipped for the 320 spec vectors —
KZG pairing checks are *not* post-quantum, which is precisely why the
EigenDA tier is optional and the anchor chain's signature layer is
SLH-DSA/WOTS+C: the PQ posture of the settlement layer does not weaken
by adding a KZG transport tier.

## What is implemented vs evaluated

- Implemented: sidecar construction + batch KZG validation
  (`zoda-ethrex`), EIP-7594 cell extension
  (`to_data_column_sidecars`), EigenDA mainnet config surface,
  `zoda-bench eigenda` section (existing pipeline benchmarks).
- Evaluated, not wired live: the disperser/relay network client
  (`POST /dispense`, retrieval flow). No production account exists;
  the committee tier is the active DA. Recommendation: wire the
  disperser client when burst capacity beyond ~2-3× the committee
  ceiling is actually needed — the API surface is already in
  `zoda-bridges::BridgeMessage` (KZG commitment + inclusion proof)
  and validated end-to-end by the bench pipeline.

## Decision

**Proceed with EigenDA as the designated scale-out tier**, behind the
feature flag pattern already used for `zoda-da`. Do not make it load-
bearing for the settlement cadence: the committee tier at 7.12 MB/s
(4 cores) already clears the venue's L2 blob-batch production with
4.6× margin (see SETTLEMENT_DA.md), and the anchor chain never depends
on it.
