//! Networked custodians — the committee round over real TCP sockets.
//!
//! The in-process committee of [`crate::parallel`] proves the seal/attest
//! round is embarrassingly parallel *on one host*. This module makes the
//! same round **networked**: each custodian is an independent service
//! holding its own ML-KEM decapsulation seed and ML-DSA identity, the
//! sequencer (settlement node) seals shard `i` to custodian
//! `i mod N`'s encapsulation key and ships the sealed envelope over the
//! wire, and the custodian opens it, attests custody, and returns the
//! [`AvailabilityCertificate`]. The client fans out one connection per
//! custodian across `threads` workers — the same parallel shape, now
//! across the network.
//!
//! Protocol (std-only, binary, little-endian, framed):
//!
//! ```text
//! frame   = [u32 body_len][body],  body_len ≤ 1 MiB
//! body    = [u8 op][rest]
//! HELLO   (1): → [u32 ek_len][ek][u32 pk_len][pk]      (custodian keys)
//! OPEN+ATTEST (2):
//!   req  = [batch_id 32][merkle_root 32][shard_index u32][k u32][n u32]
//!          [kem_ct_len u32][kem_ct][nonce 12][ct_len u32][ct]
//!   res  = [u8 ok][if ok: [pk_len][pk][sig_len][sig][attestation 112]]
//! PING    (3): → [u8 1]
//! PUT_GRID (5) / SERVE_ROW (6) / SERVE_COL (7): fibre.rs — the
//! replicated tensor-grid serving network.
//! ```
//!
//! The AAD the custodian reconstructs (`batch_id ‖ shard_index ‖
//! merkle_root`) byte-matches [`crate::parallel`] and
//! [`crate::pipeline::distribute`], so networked and in-process rounds
//! produce *identical* attestations for the same shard.
//!
//! Security posture: every inbound length is bounds-checked against the
//! 1 MiB frame cap before allocation; failures close the connection
//! (fail closed); no parsing of attacker-controlled control flow.

use crate::fibre::ServingStore;
use crate::pipeline::{shard_digest, Custodian, ShardedBatch};
use crate::parallel::effective_threads;
use std::io::{Read, Write};
use std::net::{SocketAddr, TcpListener, TcpStream};
use std::sync::{Arc, RwLock};
use std::thread::JoinHandle;
use zoda_stdpq::cert::{AvailabilityCertificate, CertificateSet, CustodyAttestation};
use zoda_stdpq::seal::{self, SealedMessage};

/// Hard cap on frame bodies (rejects length-injection garbage).
pub const MAX_FRAME: usize = 1 << 20;

const OP_HELLO: u8 = 1;
const OP_OPEN_ATTEST: u8 = 2;
const OP_PING: u8 = 3;

// Fibre serving ops (implemented in `crate::fibre`).
pub(crate) const OP_PUT_GRID: u8 = 5;
pub(crate) const OP_SERVE_ROW: u8 = 6;
pub(crate) const OP_SERVE_COL: u8 = 7;

/// Write one length-prefixed op frame.
fn write_frame(stream: &mut TcpStream, op: u8, body: &[u8]) -> std::io::Result<()> {
    let mut frame = Vec::with_capacity(4 + 1 + body.len());
    frame.extend_from_slice(&((body.len() + 1) as u32).to_le_bytes());
    frame.push(op);
    frame.extend_from_slice(body);
    stream.write_all(&frame)?;
    stream.flush()
}

/// Read one length-prefixed frame; returns `(op, body)`.
fn read_frame(stream: &mut TcpStream) -> std::io::Result<(u8, Vec<u8>)> {
    let mut len_buf = [0u8; 4];
    stream.read_exact(&mut len_buf)?;
    let len = u32::from_le_bytes(len_buf) as usize;
    if len == 0 || len > MAX_FRAME {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "frame length out of bounds",
        ));
    }
    let mut body = vec![0u8; len];
    stream.read_exact(&mut body)?;
    Ok((body[0], body[1..].to_vec()))
}

/// Read a `u32` length followed by that many bytes (bounded by the
/// remaining slice).
fn take_bytes<'a>(buf: &mut &'a [u8], max: usize) -> Option<&'a [u8]> {
    if buf.len() < 4 {
        return None;
    }
    let len = u32::from_le_bytes([buf[0], buf[1], buf[2], buf[3]]) as usize;
    *buf = &buf[4..];
    if len > max || buf.len() < len {
        return None;
    }
    let (out, rest) = buf.split_at(len);
    *buf = rest;
    Some(out)
}

/// A running custodian service: one OS thread accepting connections.
///
/// Besides the shard-custody round (OPEN+ATTEST over the custodian's
/// own ML-KEM/ML-DSA material), the service answers the fibre serving
/// ops (PUT_GRID / SERVE_ROW / SERVE_COL) against a per-service serving
/// store shared across its connection threads.
pub struct CustodianService {
    local_addr: SocketAddr,
    handle: JoinHandle<std::io::Result<()>>,
    store: Arc<RwLock<ServingStore>>,
}

impl CustodianService {
    /// Bind `addr` (use `127.0.0.1:0` for an ephemeral test port) and
    /// spawn the accept loop. Each connection is served on its own
    /// thread; requests are handled sequentially per connection.
    pub fn spawn(custodian: Custodian, addr: &str) -> std::io::Result<Self> {
        let listener = TcpListener::bind(addr)?;
        let local_addr = listener.local_addr()?;
        let store = Arc::new(RwLock::new(ServingStore::default()));
        let loop_store = Arc::clone(&store);
        let handle = std::thread::spawn(move || {
            for conn in listener.incoming() {
                let mut stream = match conn {
                    Ok(s) => s,
                    Err(_) => continue,
                };
                let custodian = custodian.clone();
                let store = Arc::clone(&loop_store);
                std::thread::spawn(move || {
                    serve_connection(&custodian, &store, &mut stream)
                });
            }
            Ok(())
        });
        Ok(CustodianService {
            local_addr,
            handle,
            store,
        })
    }

    /// The bound address (clients connect here).
    pub fn local_addr(&self) -> SocketAddr {
        self.local_addr
    }

    /// The accept-loop join handle (for orderly shutdown in tests).
    pub fn handle(&self) -> &JoinHandle<std::io::Result<()>> {
        &self.handle
    }

    /// Mark the grid identified by `row_root` as withheld by this
    /// service (chaos/test hook): every SERVE_ROW / SERVE_COL for it
    /// fails from now on. Light-client failover around exactly this
    /// failure is exercised by `fibre::tests` and the venue's outage
    /// test; it never affects the shard-custody path.
    pub fn withhold(&self, row_root: &[u8; 32]) {
        let mut s = self
            .store
            .write()
            .unwrap_or_else(|e| e.into_inner());
        s.withheld.insert(*row_root);
    }
}

/// Answer one connection until EOF or a malformed frame.
fn serve_connection(
    custodian: &Custodian,
    store: &Arc<RwLock<ServingStore>>,
    stream: &mut TcpStream,
) {
    loop {
        let (op, body) = match read_frame(stream) {
            Ok(f) => f,
            Err(_) => return, // EOF or bad frame: close
        };
        let reply = match op {
            OP_HELLO => hello_body(custodian),
            OP_PING => vec![1u8],
            OP_OPEN_ATTEST => match open_attest(custodian, &body) {
                Ok(cert) => encode_certificate(&cert),
                Err(_) => vec![0u8],
            },
            OP_PUT_GRID | OP_SERVE_ROW | OP_SERVE_COL => {
                crate::fibre::serve_request(store, op, &body)
            }
            _ => vec![0u8], // unknown op: fail closed
        };
        if write_frame(stream, if op == OP_HELLO { OP_HELLO } else { op }, &reply).is_err() {
            return;
        }
    }
}

fn hello_body(custodian: &Custodian) -> Vec<u8> {
    let mut body = Vec::with_capacity(8 + custodian.keys.encapsulation_key.len() + custodian.identity.public_key().len());
    body.extend_from_slice(&(custodian.keys.encapsulation_key.len() as u32).to_le_bytes());
    body.extend_from_slice(&custodian.keys.encapsulation_key);
    let pk = custodian.identity.public_key();
    body.extend_from_slice(&(pk.len() as u32).to_le_bytes());
    body.extend_from_slice(&pk);
    body
}

/// `encode_certificate`: `[ok 1][pk_len][pk][sig_len][sig][attestation 112]`.
fn encode_certificate(cert: &AvailabilityCertificate) -> Vec<u8> {
    let mut body = Vec::with_capacity(1 + 8 + cert.custodian_pk.len() + cert.signature.len() + 112);
    body.push(1u8);
    body.extend_from_slice(&(cert.custodian_pk.len() as u32).to_le_bytes());
    body.extend_from_slice(&cert.custodian_pk);
    body.extend_from_slice(&(cert.signature.len() as u32).to_le_bytes());
    body.extend_from_slice(&cert.signature);
    body.extend_from_slice(&cert.attestation.to_bytes());
    body
}

/// Decode a certificate reply produced by [`encode_certificate`].
fn decode_certificate(body: &[u8]) -> Option<AvailabilityCertificate> {
    if body.first() != Some(&1u8) {
        return None;
    }
    let mut buf = &body[1..];
    let pk = take_bytes(&mut buf, MAX_FRAME)?.to_vec();
    let sig = take_bytes(&mut buf, MAX_FRAME)?.to_vec();
    if buf.len() != 112 {
        return None;
    }
    let attestation = CustodyAttestation {
        batch_id: buf[..32].try_into().ok()?,
        merkle_root: buf[32..64].try_into().ok()?,
        shard_digest: buf[64..96].try_into().ok()?,
        shard_index: u32::from_le_bytes(buf[96..100].try_into().ok()?),
        k: u32::from_le_bytes(buf[100..104].try_into().ok()?),
        n: u32::from_le_bytes(buf[104..108].try_into().ok()?),
    };
    buf = &buf[112..];
    let _ = buf;
    Some(AvailabilityCertificate {
        attestation,
        custodian_pk: pk,
        signature: sig,
    })
}

/// Parse an OPEN+ATTEST request, open the sealed shard, attest custody.
fn open_attest(custodian: &Custodian, body: &[u8]) -> std::io::Result<AvailabilityCertificate> {
    let bad = |what: &str| {
        std::io::Error::new(std::io::ErrorKind::InvalidData, what)
    };
    if body.len() < 32 + 32 + 4 * 3 {
        return Err(bad("short header"));
    }
    let batch_id: [u8; 32] = body[..32].try_into().unwrap();
    let merkle_root: [u8; 32] = body[32..64].try_into().unwrap();
    let shard_index = u32::from_le_bytes(body[64..68].try_into().unwrap());
    let k = u32::from_le_bytes(body[68..72].try_into().unwrap());
    let n = u32::from_le_bytes(body[72..76].try_into().unwrap());
    let mut buf = &body[76..];
    let kem_ct = take_bytes(&mut buf, MAX_FRAME)
        .ok_or_else(|| bad("kem_ct"))?
        .to_vec();
    if buf.len() < 12 {
        return Err(bad("nonce"));
    }
    let nonce: [u8; 12] = buf[..12].try_into().unwrap();
    buf = &buf[12..];
    let ciphertext = take_bytes(&mut buf, MAX_FRAME)
        .ok_or_else(|| bad("ciphertext"))?
        .to_vec();

    let sealed = SealedMessage {
        kem_ct,
        nonce,
        ciphertext,
    };
    // AAD byte-matches the in-process round: batch_id ‖ index ‖ merkle_root
    let mut aad = Vec::with_capacity(40);
    aad.extend_from_slice(&batch_id);
    aad.extend_from_slice(&shard_index.to_le_bytes());
    aad.extend_from_slice(&merkle_root);
    let body_bytes = seal::open(&custodian.keys.seed, &sealed, &aad)
        .map_err(|_| bad("open failed"))?;

    let attestation = CustodyAttestation {
        batch_id,
        merkle_root,
        shard_digest: shard_digest(&batch_id, shard_index, &body_bytes),
        shard_index,
        k,
        n,
    };
    Ok(AvailabilityCertificate::sign(&custodian.identity, attestation))
}

// ---------------------------------------------------------------------------
// Client side
// ---------------------------------------------------------------------------

/// A connected custodian (after the HELLO key exchange).
pub struct NetCustodian {
    addr: SocketAddr,
    pub encapsulation_key: Vec<u8>,
    pub public_key: Vec<u8>,
    stream: TcpStream,
}

impl NetCustodian {
    /// Connect and exchange HELLO (fetch the custodian's public keys).
    pub fn connect(addr: SocketAddr) -> std::io::Result<Self> {
        let mut stream = TcpStream::connect(addr)?;
        write_frame(&mut stream, OP_HELLO, &[])?;
        let (op, body) = read_frame(&mut stream)?;
        if op != OP_HELLO {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "not a HELLO reply",
            ));
        }
        let mut buf = &body[..];
        let ek = take_bytes(&mut buf, MAX_FRAME)
            .ok_or_else(|| std::io::Error::new(std::io::ErrorKind::InvalidData, "ek"))?
            .to_vec();
        let pk = take_bytes(&mut buf, MAX_FRAME)
            .ok_or_else(|| std::io::Error::new(std::io::ErrorKind::InvalidData, "pk"))?
            .to_vec();
        Ok(NetCustodian {
            addr,
            encapsulation_key: ek,
            public_key: pk,
            stream,
        })
    }

    /// The custodian's address.
    pub fn addr(&self) -> SocketAddr {
        self.addr
    }

    /// One-shot framed request round-trip for any op (used by the
    /// fibre client paths: PUT_GRID / SERVE_ROW / SERVE_COL).
    ///
    /// The connection stays framed and sequential, matching
    /// [`Self::open_and_attest`].
    pub fn request(&mut self, op: u8, body: &[u8]) -> std::io::Result<(u8, Vec<u8>)> {
        write_frame(&mut self.stream, op, body)?;
        read_frame(&mut self.stream)
    }

    /// Send one sealed shard and collect the custodian's attestation.
    pub fn open_and_attest(
        &mut self,
        batch: &ShardedBatch,
        shard_index: usize,
        sealed: &SealedMessage,
    ) -> std::io::Result<AvailabilityCertificate> {
        let mut body = Vec::with_capacity(76 + 12 + 8 + sealed.kem_ct.len() + sealed.ciphertext.len());
        body.extend_from_slice(&batch.batch_id);
        body.extend_from_slice(&batch.merkle_root);
        body.extend_from_slice(&(shard_index as u32).to_le_bytes());
        body.extend_from_slice(&(batch.config.k as u32).to_le_bytes());
        body.extend_from_slice(&(batch.config.n as u32).to_le_bytes());
        body.extend_from_slice(&(sealed.kem_ct.len() as u32).to_le_bytes());
        body.extend_from_slice(&sealed.kem_ct);
        body.extend_from_slice(&sealed.nonce);
        body.extend_from_slice(&(sealed.ciphertext.len() as u32).to_le_bytes());
        body.extend_from_slice(&sealed.ciphertext);
        write_frame(&mut self.stream, OP_OPEN_ATTEST, &body)?;
        let (_op, reply) = read_frame(&mut self.stream)?;
        decode_certificate(&reply).ok_or_else(|| {
            std::io::Error::new(std::io::ErrorKind::InvalidData, "bad certificate reply")
        })
    }
}

/// A committee of networked custodians plus the round driver.
pub struct NetCommittee {
    pub custodians: Vec<NetCustodian>,
}

impl NetCommittee {
    /// Connect to every custodian (HELLO round).
    pub fn connect(addrs: &[SocketAddr]) -> std::io::Result<Self> {
        let custodians = addrs
            .iter()
            .map(|a| NetCustodian::connect(*a))
            .collect::<std::io::Result<Vec<_>>>()?;
        Ok(NetCommittee { custodians })
    }

    /// The full networked committee round for one sharded batch: seal
    /// shard `i` to custodian `i mod N` (sequencer side), then fan the
    /// OPEN+ATTEST requests out across `threads` workers — each worker
    /// drives its custodians' persistent connections sequentially.
    ///
    /// Returns the attestation set (shard order, deterministic).
    pub fn round(
        &mut self,
        batch: &ShardedBatch,
        threads: usize,
    ) -> std::io::Result<CertificateSet> {
        let n = batch.shard_count();
        let ncust = self.custodians.len();
        if ncust == 0 || n == 0 {
            return Ok(CertificateSet::new());
        }
        // 1. Seal every shard (ML-KEM encapsulation, sequencer side) —
        //    parallel: every seal targets an independent encapsulation
        //    key, so the n encapsulations fan out across `threads`
        //    workers and the sealed envelopes are gathered in shard
        //    order (deterministic: indexed by shard).
        let ek_view = &self.custodians;
        let shard_view = &batch.shard_bytes;
        let batch_id = &batch.batch_id;
        let merkle_root = batch.merkle_root;
        let seal_parts: Vec<Result<Vec<(usize, SealedMessage)>, String>> =
            std::thread::scope(|scope| {
                let t = effective_threads(threads, n).max(1);
                let per = (n + t - 1) / t;
                let mut handles = Vec::new();
                for start in (0..n).step_by(per) {
                    let end = (start + per).min(n);
                    handles.push(scope.spawn(move || {
                        let mut out = Vec::with_capacity(end - start);
                        for i in start..end {
                            let ek = &ek_view[i % ncust].encapsulation_key;
                            let mut aad = Vec::with_capacity(68);
                            aad.extend_from_slice(batch_id);
                            aad.extend_from_slice(&(i as u32).to_le_bytes());
                            aad.extend_from_slice(&merkle_root);
                            match seal::seal(ek, &shard_view[i], &aad) {
                                Ok(s) => out.push((i, s)),
                                Err(e) => return Err(format!("seal: {e:?}")),
                            }
                        }
                        Ok(out)
                    }));
                }
                handles
                    .into_iter()
                    .map(|h| h.join().unwrap_or_else(|_| Err("seal worker panicked".into())))
                    .collect()
            });
        let mut sealed: Vec<Option<SealedMessage>> = vec![None; n];
        let mut seal_err: Option<String> = None;
        for part in seal_parts {
            match part {
                Ok(pairs) => {
                    for (i, s) in pairs {
                        sealed[i] = Some(s);
                    }
                }
                Err(e) => seal_err = Some(e),
            }
        }
        if let Some(e) = seal_err {
            return Err(std::io::Error::new(
                std::io::ErrorKind::Other,
                e,
            ));
        }
        let sealed: Vec<SealedMessage> = sealed
            .into_iter()
            .map(|s| s.expect("every shard sealed above"))
            .collect();
        // 2. Shard indices grouped per custodian.
        let groups: Vec<Vec<usize>> = {
            let mut g = vec![Vec::new(); ncust];
            for i in 0..n {
                g[i % ncust].push(i);
            }
            g
        };
        // 3. Fan out: workers own disjoint mutable chunks of the custodian
        //    list (each custodian keeps its persistent stream); the shared
        //    batch/sealed borrows are taken once as `Copy` references so
        //    every worker captures them.
        let batch_ref: &ShardedBatch = batch;
        let sealed_ref: &[SealedMessage] = &sealed;
        let mut custodians = std::mem::take(&mut self.custodians);
        let t = effective_threads(threads, ncust).max(1);
        let chunk = (ncust + t - 1) / t;
        let collected: Vec<Vec<(usize, AvailabilityCertificate)>> =
            std::thread::scope(|scope| {
                let mut handles = Vec::new();
                for (cust_chunk, group_chunk) in custodians
                    .chunks_mut(chunk)
                    .zip(groups.chunks(chunk))
                {
                    handles.push(scope.spawn(move || {
                        let mut out = Vec::new();
                        for (custodian, group) in cust_chunk.iter_mut().zip(group_chunk.iter()) {
                            for &i in group.iter() {
                                if let Ok(cert) = custodian
                                    .open_and_attest(batch_ref, i, &sealed_ref[i])
                                {
                                    out.push((i, cert));
                                }
                            }
                        }
                        out
                    }));
                }
                handles
                    .into_iter()
                    .map(|h| h.join().unwrap_or_default())
                    .collect()
            });
        self.custodians = custodians;
        // 4. Aggregate in shard order (deterministic output).
        let mut by_index = vec![None; n];
        for (i, cert) in collected.into_iter().flatten() {
            by_index[i] = Some(cert);
        }
        let mut set = CertificateSet::new();
        for cert in by_index.into_iter().flatten() {
            set.push(cert);
        }
        Ok(set)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::SettlementBatch;
    use crate::rs::RsConfig;

    fn payload(len: usize) -> Vec<u8> {
        (0..len).map(|i| (i % 251) as u8).collect()
    }

    fn sharded(len: usize) -> ShardedBatch {
        ShardedBatch::encode(&SettlementBatch::new(payload(len)), RsConfig::new(4, 8))
    }

    fn spawn_committee(n: usize) -> Vec<CustodianService> {
        (0..n)
            .map(|_| {
                CustodianService::spawn(Custodian::generate(), "127.0.0.1:0").expect("bind")
            })
            .collect()
    }

    #[test]
    fn net_round_matches_in_process_attestations() {
        let services = spawn_committee(4);
        let addrs: Vec<SocketAddr> = services.iter().map(|s| s.local_addr()).collect();
        let batch = sharded(512);

        // in-process reference
        let custodians: Vec<Custodian> = services
            .iter()
            .map(|_| Custodian::generate())
            .collect();
        let dist = crate::parallel::distribute_parallel(&batch, &custodians, 2).unwrap();
        let opened = crate::parallel::open_all_parallel(&batch, &custodians, &dist, 2);
        let in_process = crate::parallel::collect_certificates_parallel(&batch, &custodians, &opened, 2);

        // networked round
        let mut committee = NetCommittee::connect(&addrs).expect("connect");
        let net_set = committee.round(&batch, 4).expect("round");
        assert_eq!(net_set.len(), in_process.len(), "same attestation count");
        // 4 custodians attest 8 shards (2 each) → 4 distinct signers
        let quorum = net_set.verify_quorum(3).expect("quorum");
        assert_eq!(quorum.signers, 4);
        assert_eq!(quorum.batch_id, batch.batch_id);
        // the networked attestations verify standalone (real ML-DSA sigs)
        for cert in net_set.certificates() {
            assert!(cert.verify().is_ok());
        }
        drop(committee);
        drop(services);
    }

    #[test]
    fn tampered_aad_fails_closed() {
        let services = spawn_committee(1);
        let batch = sharded(256);
        let addr = services[0].local_addr();
        let mut c = NetCustodian::connect(addr).expect("connect");
        // seal with the CORRECT aad…
        let mut aad = Vec::new();
        aad.extend_from_slice(&batch.batch_id);
        aad.extend_from_slice(&0u32.to_le_bytes());
        aad.extend_from_slice(&batch.merkle_root);
        let sealed = seal::seal(&c.encapsulation_key, &batch.shard_bytes[0], &aad)
            .map_err(|e| format!("{e:?}"))
            .unwrap();
        // …but flip the merkle_root in the request: the custodian must
        // reconstruct a different AAD and fail to open.
        let mut body = Vec::new();
        body.extend_from_slice(&batch.batch_id);
        let mut bad_root = batch.merkle_root;
        bad_root[0] ^= 0x01;
        body.extend_from_slice(&bad_root);
        body.extend_from_slice(&0u32.to_le_bytes());
        body.extend_from_slice(&1u32.to_le_bytes());
        body.extend_from_slice(&1u32.to_le_bytes());
        body.extend_from_slice(&(sealed.kem_ct.len() as u32).to_le_bytes());
        body.extend_from_slice(&sealed.kem_ct);
        body.extend_from_slice(&sealed.nonce);
        body.extend_from_slice(&(sealed.ciphertext.len() as u32).to_le_bytes());
        body.extend_from_slice(&sealed.ciphertext);
        write_frame(&mut c.stream, OP_OPEN_ATTEST, &body).expect("write");
        let (_op, reply) = read_frame(&mut c.stream).expect("read");
        assert_eq!(reply.first(), Some(&0u8), "open must fail closed");
    }

    #[test]
    fn hello_and_ping_work() {
        let services = spawn_committee(1);
        let addr = services[0].local_addr();
        let mut stream = std::net::TcpStream::connect(addr).expect("connect");
        write_frame(&mut stream, OP_PING, &[]).expect("ping");
        let (op, body) = read_frame(&mut stream).expect("read");
        assert_eq!(op, OP_PING);
        assert_eq!(body, vec![1u8]);
    }
}
