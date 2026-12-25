//! Parallel committee round — the custodian seal and attest operations are
//! independent, so they fan out across cores.
//!
//! The sequential round in [`crate::pipeline`] costs `n × (ML-KEM
//! encapsulate + ML-DSA-65 sign)` on one core — roughly 54 ms per batch at
//! the production shape (32 custodians). Every seal targets a *different*
//! custodian's encapsulation key and every attestation is signed by a
//! *different* custodian identity, so the whole round is embarrassingly
//! parallel: with `std::thread::scope` and a thread-per-core pool, the
//! per-batch PQ cost drops to the slowest single seal+attest pair — the
//! ~4 ms class on 16 cores (measured by `zoda-bench settle`).
//!
//! No new dependencies: `std::thread::scope` only, panic-free closures,
//! results collected in deterministic shard order.

use crate::pipeline::{Custodian, Distribution, ShardedBatch};
use zoda_stdpq::cert::{AvailabilityCertificate, CertificateSet, CustodyAttestation};
use zoda_stdpq::seal::{self, SealedMessage};

/// AAD for shard `index` of `batch` (must byte-match the sequential path).
fn shard_aad(batch: &ShardedBatch, index: usize) -> Vec<u8> {
    let mut aad = Vec::with_capacity(40);
    aad.extend_from_slice(&batch.batch_id);
    aad.extend_from_slice(&(index as u32).to_le_bytes());
    aad.extend_from_slice(&batch.merkle_root);
    aad
}

/// Resolve the effective thread count: `0` = one per available core,
/// clamped to the work size.
pub fn effective_threads(requested: usize, work: usize) -> usize {
    let auto = std::thread::available_parallelism()
        .map(|c| c.get())
        .unwrap_or(1);
    let t = if requested == 0 { auto } else { requested };
    t.min(work.max(1)).max(1)
}

/// Split `work` indices into `threads` contiguous chunks (at least one
/// index each; empty chunks are dropped).
fn chunks(work: usize, threads: usize) -> Vec<(usize, usize)> {
    let t = threads.min(work).max(1);
    let per = (work + t - 1) / t;
    (0..t)
        .map(|i| {
            let start = i * per;
            let end = ((i + 1) * per).min(work);
            (start, end)
        })
        .filter(|(s, e)| s < e)
        .collect()
}

/// [`crate::pipeline::distribute`], parallel: seal shard `i` to custodian
/// `i mod custodians.len()` across `threads` workers.
///
/// Returns `None` (like the sequential version) if the committee is
/// empty or any seal fails.
pub fn distribute_parallel(
    batch: &ShardedBatch,
    custodians: &[Custodian],
    threads: usize,
) -> Option<Distribution> {
    let n = batch.shard_count();
    if custodians.is_empty() || n == 0 {
        return None;
    }
    let parts: Vec<Vec<Option<SealedMessage>>> = std::thread::scope(|scope| {
        let handles: Vec<_> = chunks(n, effective_threads(threads, n))
            .into_iter()
            .map(|(start, end)| {
                scope.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for i in start..end {
                        let custodian = &custodians[i % custodians.len()];
                        let aad = shard_aad(batch, i);
                        let s =
                            seal::seal(&custodian.keys.encapsulation_key, &batch.shard_bytes[i], &aad)
                                .ok();
                        out.push(s);
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_default())
            .collect()
    });
    let mut sealed: Vec<SealedMessage> = Vec::with_capacity(n);
    let mut all_ok = true;
    for part in parts {
        for item in part {
            match item {
                Some(s) => sealed.push(s),
                None => all_ok = false,
            }
        }
    }
    if !all_ok {
        return None;
    }
    Some(Distribution {
        sealed,
        aad: batch.batch_id.to_vec(),
    })
}

/// [`Custodian::open_sealed`] for every shard, parallel: custodian `i`
/// decapsulates and opens its sealed shard (or `None` on AEAD failure,
/// exactly like the sequential path's `.ok()`).
pub fn open_all_parallel(
    batch: &ShardedBatch,
    custodians: &[Custodian],
    dist: &Distribution,
    threads: usize,
) -> Vec<Option<Vec<u8>>> {
    let n = batch.shard_count();
    if n == 0 || custodians.is_empty() {
        return vec![None; dist.sealed.len()];
    }
    let parts: Vec<Vec<Option<Vec<u8>>>> = std::thread::scope(|scope| {
        let handles: Vec<_> = chunks(n, effective_threads(threads, n))
            .into_iter()
            .map(|(start, end)| {
                scope.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for i in start..end {
                        if let Some(custodian) = custodians.get(i % custodians.len()) {
                            let aad = shard_aad(batch, i);
                            out.push(custodian.open_sealed(&dist.sealed[i], &aad).ok());
                        } else {
                            out.push(None);
                        }
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_default())
            .collect()
    });
    let mut opened = Vec::with_capacity(n);
    for part in parts {
        opened.extend(part);
    }
    opened
}

/// [`crate::pipeline::collect_certificates`], parallel: each custodian
/// signs its ML-DSA-65 custody attestation on its own core; certificates
/// are aggregated in shard order (deterministic output).
pub fn collect_certificates_parallel(
    batch: &ShardedBatch,
    custodians: &[Custodian],
    opened: &[Option<Vec<u8>>],
    threads: usize,
) -> CertificateSet {
    let n = opened.len().min(batch.shard_count());
    let parts: Vec<Vec<Option<AvailabilityCertificate>>> = std::thread::scope(|scope| {
        let handles: Vec<_> = chunks(n, effective_threads(threads, n))
            .into_iter()
            .map(|(start, end)| {
                scope.spawn(move || {
                    let mut out = Vec::with_capacity(end - start);
                    for i in start..end {
                        let attestation = match opened.get(i).and_then(|b| b.as_ref()) {
                            Some(body) => {
                                let digest = crate::shard_digest(&batch.batch_id, i as u32, body);
                                Some(CustodyAttestation {
                                    batch_id: batch.batch_id,
                                    merkle_root: batch.merkle_root,
                                    shard_digest: digest,
                                    shard_index: i as u32,
                                    k: batch.config.k as u32,
                                    n: batch.config.n as u32,
                                })
                            }
                            None => None,
                        };
                        let cert = attestation.map(|a| {
                            let custodian = &custodians[i % custodians.len()];
                            AvailabilityCertificate::sign(&custodian.identity, a)
                        });
                        out.push(cert);
                    }
                    out
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_default())
            .collect()
    });
    let mut set = CertificateSet::new();
    for part in parts {
        for cert in part {
            if let Some(cert) = cert {
                set.push(cert);
            }
        }
    }
    set
}

/// [`zoda_stdpq::cert::CertificateSet::verify_quorum`], parallel: the
/// per-certificate ML-DSA verifications are independent, so they fan
/// out across `threads` workers; the distinct-signer aggregation (the
/// flip-flop guard included) then runs serially over the *valid*
/// certificates in certificate order — byte-identical outcomes to the
/// sequential [`zoda_stdpq::cert::CertificateSet::verify_quorum`],
/// including the `BadSignature` error for a below-threshold quorum.
///
/// On the production shape (32 certificates) this cuts the quorum
/// stage from `32 × ML-DSA-verify` serial to `8 × ML-DSA-verify` per
/// worker on four cores.
pub fn verify_quorum_parallel(
    set: &CertificateSet,
    threshold: usize,
    threads: usize,
) -> Result<zoda_stdpq::cert::QuorumResult, zoda_stdpq::StdPqError> {
    let certs = set.certificates();
    let n = certs.len();
    // 1. Parallel per-certificate verification; results gathered in
    //    chunk order, and chunk order is certificate order (contiguous
    //    chunks), so the flattened flags align with `certs`.
    let flags: Vec<bool> = std::thread::scope(|scope| {
        let pieces = chunks(n, effective_threads(threads, n));
        let handles: Vec<_> = pieces
            .iter()
            .map(|(start, end)| {
                let certs: &[zoda_stdpq::cert::AvailabilityCertificate] = &certs[*start..*end];
                scope.spawn(move || {
                    certs
                        .iter()
                        .map(|cert| cert.verify().is_ok())
                        .collect::<Vec<bool>>()
                })
            })
            .collect();
        let mut flags = vec![false; n];
        let mut consumed = 0usize;
        for ((start, end), h) in pieces.iter().zip(handles) {
            match h.join() {
                Ok(part) => {
                    for (i, f) in (*start..*end).zip(part) {
                        flags[i] = f;
                    }
                    consumed += end - start;
                }
                // A panicking worker contributes `false` for its whole
                // chunk (fail closed, exactly like an invalid cert).
                Err(_) => {
                    consumed += end - start;
                }
            }
        }
        debug_assert_eq!(consumed, n);
        flags
    });

    // 2. Serial aggregation over the valid certificates, in order —
    //    the exact logic of the sequential verify_quorum.
    let mut distinct: Vec<(Vec<u8>, zoda_stdpq::cert::CustodyAttestation)> = Vec::new();
    let mut valid_count = 0usize;
    let mut invalid_count = 0usize;
    for (cert, ok) in certs.iter().zip(flags.iter()) {
        if !ok {
            invalid_count += 1;
            continue;
        }
        valid_count += 1;
        match distinct.iter().position(|(pk, _)| *pk == cert.custodian_pk) {
            Some(i) => {
                if distinct[i].1.batch_id != cert.attestation.batch_id
                    || distinct[i].1.merkle_root != cert.attestation.merkle_root
                {
                    return Err(zoda_stdpq::StdPqError::BadSignature);
                }
            }
            None => distinct.push((cert.custodian_pk.clone(), cert.attestation.clone())),
        }
    }
    if distinct.len() >= threshold {
        Ok(zoda_stdpq::cert::QuorumResult {
            signers: distinct.len(),
            valid_certificates: valid_count,
            invalid_certificates: invalid_count,
            batch_id: distinct[0].1.batch_id,
            merkle_root: distinct[0].1.merkle_root,
        })
    } else {
        Err(zoda_stdpq::StdPqError::BadSignature)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::{collect_certificates, distribute, SettlementBatch};
    use crate::rs::RsConfig;

    fn batch(len: usize) -> ShardedBatch {
        let payload: Vec<u8> = (0..len).map(|i| (i % 251) as u8).collect();
        ShardedBatch::encode(&SettlementBatch::new(payload), RsConfig::new(4, 8))
    }

    fn committee(n: usize) -> Vec<Custodian> {
        (0..n).map(|_| Custodian::generate()).collect()
    }

    #[test]
    fn parallel_distribution_opens_every_shard() {
        let sharded = batch(512);
        let custodians = committee(8);
        let seq = distribute(&sharded, &custodians).unwrap();
        let par = distribute_parallel(&sharded, &custodians, 4).unwrap();
        assert_eq!(seq.sealed.len(), par.sealed.len());
        // every sealed message must open under its custodian and equal
        // the original shard body
        let opened = open_all_parallel(&sharded, &custodians, &par, 4);
        for i in 0..sharded.shard_count() {
            assert_eq!(opened[i].as_ref().unwrap(), &sharded.shard_bytes[i]);
        }
    }

    #[test]
    fn parallel_certificates_form_quorum() {
        let sharded = batch(256);
        let custodians = committee(8);
        let dist = distribute_parallel(&sharded, &custodians, 4).unwrap();
        let opened = open_all_parallel(&sharded, &custodians, &dist, 4);
        let set = collect_certificates_parallel(&sharded, &custodians, &opened, 4);
        assert_eq!(set.len(), 8);
        let quorum = set.verify_quorum(5).unwrap();
        assert_eq!(quorum.signers, 8);
        assert_eq!(quorum.batch_id, sharded.batch_id);
        // sequential path agrees on signer count
        let seq_set = collect_certificates(&sharded, &custodians, &opened);
        assert_eq!(seq_set.len(), set.len());
    }

    #[test]
    fn thread_counts_are_effective_and_bounded() {
        assert_eq!(effective_threads(64, 3), 3, "clamped to work size");
        assert_eq!(effective_threads(1, 0), 1, "empty work still yields 1");
        let auto = effective_threads(0, 64);
        assert!(auto >= 1 && auto <= 64);
    }

    #[test]
    fn single_thread_path_matches_multi_thread_result() {
        let sharded = batch(128);
        let custodians = committee(4);
        let d1 = distribute_parallel(&sharded, &custodians, 1).unwrap();
        let d4 = distribute_parallel(&sharded, &custodians, 4).unwrap();
        let o1 = open_all_parallel(&sharded, &custodians, &d1, 1);
        let o4 = open_all_parallel(&sharded, &custodians, &d4, 4);
        // both must decode every shard body identically
        for i in 0..sharded.shard_count() {
            assert_eq!(o1[i].as_ref().unwrap(), o4[i].as_ref().unwrap());
        }
    }
}
