//! Fibre — the replicated tensor-grid serving network.
//!
//! The committee round of [`crate::net`] is one availability model
//! (custody attestations, committee trust). This module is the other:
//! **nobody is trusted**. A settlement payload's tensor grids
//! ([`crate::sampling::TensorGrid`]) are pushed to every custodian
//! service, each of which independently re-derives the extended
//! `2m × 2k` codeword and its Merkle trees and then serves random
//! rows/columns (with inclusion proofs) to any light client that asks.
//! The client verifies every served line against the grid's public
//! commitment — a serving peer cannot forge a line (Merkle + Fiat–Shamir
//! projections) and cannot replay one from a different grid (the root
//! binds it).
//!
//! This is the Celestia "Fibre" shape: RS/tensor-coded blobs, replicated
//! across a serving fleet, sampled by light clients with replica
//! failover. The client ([`FibreSampler`]) draws lines until the exact
//! rectangle-escape bound reaches the target (2^-40 default) and, per
//! fetch, rotates through the replicas until one serves the line — one
//! withholding replica is transparent; a line is "missing" only when
//! every replica withholds it, and any *served but invalid* line ends
//! the session with `Rejected`.
//!
//! Wire (little-endian, framed by [`crate::net`], cap 1 MiB):
//!
//! ```text
//! PUT_GRID   (5) req = [row_root 32][m u32][k u32][elems 32 × m·k]
//!                res = [u8 ok]          (ok only if the re-derived
//!                                     commitment matches row_root)
//! PUT_GRID body = 40-byte header + m·k elements of 32 bytes each
//! SERVE_ROW  (6) req = [row_root 32][index u32]
//!                res = [count u32][elems 32 × count][path_len u32]
//!                      [per node: sibling 32, is_left u8]   — or empty
//! SERVE_COL  (7)   same shape over columns
//! ```
//!
//! The data grid (not the extended codeword) is what travels on
//! PUT_GRID — 4× less wire — because the extended grid and every
//! commitment is a deterministic function of `(m, k, data)`; the
//! custodian re-derives it and *checks* the claimed row-root before
//! storing, so a publisher cannot park a grid under a false root.
//!
//! Security posture: fail-closed parsing of every attacker-controlled
//! length; empty reply = line missing (never an error); transport
//! errors at the sampler are the same as "this replica did not serve"
//! (failover continues); no committee trust anywhere on the client path.

use crate::net::{NetCustodian, NetCommittee, OP_PUT_GRID, OP_SERVE_COL, OP_SERVE_ROW};
use crate::sampling::TensorGrid;
use std::collections::{HashMap, HashSet};
use std::io;
use std::net::SocketAddr;
use std::sync::{Arc, RwLock};
use zoda_core::{Matrix, ZodaParams, ZodaProver, ZodaPublic};
use zoda_das::session::{
    run_attested_session, AttestedOracle, AttestedSample, DasSessionReport, SessionConfig,
};
use zoda_math::merkle::MerkleProof;
use zoda_math::{Fr, PrimeField, ZodaRng};

// ---------------------------------------------------------------------------
// Server side
// ---------------------------------------------------------------------------

/// One grid held by a custodian service: the data grid it accepted plus
/// the extended codeword and trees it re-derived from it.
struct ServedGrid {
    params: ZodaParams,
    prover: ZodaProver,
}

/// A custodian service's serving state, shared across that service's
/// connection threads (PUT_GRID writers and SERVE readers).
#[derive(Default)]
pub(crate) struct ServingStore {
    grids: HashMap<[u8; 32], ServedGrid>,
    pub(crate) withheld: HashSet<[u8; 32]>,
}

/// Lock helpers robust against a poisoned guard (a panicking connection
/// thread must not take the whole serving store down with it).
///
/// The store is an RwLock: SERVE_ROW / SERVE_COL hold only a read lock
/// (row/column proofs over a grid are pure functions of the stored
/// codeword), so concurrent light clients sample in parallel on one
/// custodian; only PUT_GRID (a store insert) takes the write side.
fn rlock(store: &RwLock<ServingStore>) -> std::sync::RwLockReadGuard<'_, ServingStore> {
    store.read().unwrap_or_else(|e| e.into_inner())
}

fn wlock(store: &RwLock<ServingStore>) -> std::sync::RwLockWriteGuard<'_, ServingStore> {
    store.write().unwrap_or_else(|e| e.into_inner())
}

/// Handle one fibre op. Returns the reply body; an **empty** body means
/// "line not served" (missing, withheld, or unknown grid — never an
/// error: failover is the client's business).
pub(crate) fn serve_request(
    store: &Arc<RwLock<ServingStore>>,
    op: u8,
    body: &[u8],
) -> Vec<u8> {
    match op {
        OP_PUT_GRID => {
            let mut s = wlock(store);
            match put_grid(&mut s, body) {
                Ok(()) => vec![1u8],
                Err(_) => vec![0u8],
            }
        }
        OP_SERVE_ROW => {
            let s = rlock(store);
            serve_line(&s, body, true)
        }
        OP_SERVE_COL => {
            let s = rlock(store);
            serve_line(&s, body, false)
        }
        _ => vec![], // unreachable from net.rs dispatch; fail closed
    }
}

/// PUT_GRID: parse `[row_root 32][m u32][k u32][elems 32 × m·k]`,
/// rebuild the data matrix, re-derive the commitment, and accept only if
/// the derived row root matches the claimed one.
fn put_grid(store: &mut ServingStore, body: &[u8]) -> Result<(), &'static str> {
    if body.len() < 40 {
        return Err("short body");
    }
    let row_root: [u8; 32] = body[..32]
        .try_into()
        .map_err(|_| "root")?;
    let m = u32::from_le_bytes(body[32..36].try_into().map_err(|_| "m")?) as usize;
    let k = u32::from_le_bytes(body[36..40].try_into().map_err(|_| "k")?) as usize;
    // Shape sanity: powers of two (ZodaParams::new asserts this), and the
    // element area must fit the frame cap even for adversarial m·k.
    if m == 0 || k == 0 || !m.is_power_of_two() || !k.is_power_of_two() {
        return Err("shape");
    }
    let elems = m.checked_mul(k).ok_or("overflow")?;
    let expect = 40usize
        .checked_add(elems.checked_mul(32).ok_or("overflow")?)
        .ok_or("overflow")?;
    if body.len() != expect {
        return Err("length");
    }
    let mut elements = Vec::with_capacity(elems);
    for i in 0..elems {
        let raw: [u8; 32] = body[40 + i * 32..40 + (i + 1) * 32]
            .try_into()
            .map_err(|_| "elem")?;
        elements.push(Fr::from_le_bytes_mod_order(&raw));
    }
    let data = Matrix::from_row_major(m, k, elements);
    let params = ZodaParams::new(m, k);
    let prover = params.commit(&data);
    let derived = prover
        .public
        .as_ref()
        .map(|p| p.row_root)
        .ok_or("no public")?;
    if derived != row_root {
        return Err("commitment mismatch");
    }
    store.grids.insert(row_root, ServedGrid { params, prover });
    Ok(())
}

/// SERVE_ROW / SERVE_COL: look the grid up, refuse withheld grids, and
/// serve the attested line (data + Merkle audit path).
fn serve_line(store: &ServingStore, body: &[u8], is_row: bool) -> Vec<u8> {
    if body.len() != 36 {
        return vec![]; // malformed: not served
    }
    let Ok(root) = body[..32].try_into() as Result<[u8; 32], _> else {
        return vec![];
    };
    let index = u32::from_le_bytes([body[32], body[33], body[34], body[35]]) as usize;
    if store.withheld.contains(&root) {
        return vec![];
    }
    let Some(grid) = store.grids.get(&root) else {
        return vec![];
    };
    // Bounds before any indexing (attacker-controlled index).
    let in_bounds = if is_row {
        index < grid.params.extended_rows()
    } else {
        index < grid.params.extended_cols()
    };
    if !in_bounds {
        return vec![];
    }
    let (data, proof) = if is_row {
        (grid.prover.matrix.row(index), grid.prover.row_proof(index))
    } else {
        (grid.prover.matrix.col(index), grid.prover.col_proof(index))
    };
    match proof {
        Some(proof) => ser_sample(&data, &proof),
        None => vec![],
    }
}

/// Serialize one attested line: `[count u32][elems 32 × count][path_len
/// u32][per node: sibling 32, is_left u8]`.
fn ser_sample(data: &[Fr], proof: &MerkleProof) -> Vec<u8> {
    let mut out =
        Vec::with_capacity(4 + data.len() * 32 + 4 + proof.path.len() * 33);
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    for x in data.iter() {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out.extend_from_slice(&(proof.path.len() as u32).to_le_bytes());
    for (sibling, is_left) in proof.path.iter() {
        out.extend_from_slice(sibling);
        out.push(*is_left as u8);
    }
    out
}

/// Parse [`ser_sample`] output (strict: exact-length match).
fn de_sample(body: &[u8]) -> Option<AttestedSample> {
    if body.len() < 8 {
        return None;
    }
    let count = u32::from_le_bytes(body[..4].try_into().ok()?) as usize;
    if body.len() < 4 + count * 32 + 4 {
        return None;
    }
    let mut data = Vec::with_capacity(count);
    for i in 0..count {
        let raw: [u8; 32] = body[4 + i * 32..4 + (i + 1) * 32].try_into().ok()?;
        data.push(Fr::from_le_bytes_mod_order(&raw));
    }
    let off = 4 + count * 32;
    let path_n = u32::from_le_bytes(body[off..off + 4].try_into().ok()?) as usize;
    let off = off + 4;
    if body.len() != off + path_n * 33 {
        return None;
    }
    let mut path = Vec::with_capacity(path_n);
    for i in 0..path_n {
        let at = off + i * 33;
        let sibling: [u8; 32] = body[at..at + 32].try_into().ok()?;
        let is_left = body[at + 32] == 1;
        path.push((sibling, is_left));
    }
    Some(AttestedSample {
        data,
        proof: MerkleProof { path },
    })
}

// ---------------------------------------------------------------------------
// Publisher side
// ---------------------------------------------------------------------------

/// Build the PUT_GRID body for one grid: the data grid travels (not the
/// extended codeword); the claimed root is checked server-side.
fn put_body(grid: &TensorGrid) -> Vec<u8> {
    let row_root = grid.public().map(|p| p.row_root).unwrap_or_default();
    let (m, k) = (grid.params.m, grid.params.k);
    let mut body = Vec::with_capacity(44 + m * k * 32);
    body.extend_from_slice(&row_root);
    body.extend_from_slice(&(m as u32).to_le_bytes());
    body.extend_from_slice(&(k as u32).to_le_bytes());
    for r in 0..m {
        for c in 0..k {
            body.extend_from_slice(&grid.data.get(r, c).to_le_bytes());
        }
    }
    body
}

/// Publish one tensor grid's data to every custodian in the committee.
///
/// Each custodian re-derives the full extended codeword and commitments
/// from the data grid and accepts the grid only if the derived row root
/// matches the claimed one, so all replicas end up serving lines that
/// verify against the publisher's [`ZodaPublic`].
///
/// The PUT_GRID fan-out is parallel: every custodian is an independent
/// TCP connection re-deriving the codeword on its own core, so the
/// workers own disjoint mutable chunks of the custodian list and the
/// wall time drops to the slowest single replica.
pub fn publish(grid: &TensorGrid, committee: &mut NetCommittee) -> io::Result<()> {
    let body = put_body(grid);
    let body_ref = &body;
    let n = committee.custodians.len();
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no serving replicas to publish to",
        ));
    }
    let threads = crate::parallel::effective_threads(0, n).max(1);
    let per = (n + threads - 1) / threads;
    let mut custodians = std::mem::take(&mut committee.custodians);
    let results: Vec<Option<io::Error>> = std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for chunk in custodians.as_mut_slice().chunks_mut(per) {
            handles.push(scope.spawn(move || {
                let mut err = None;
                for custodian in chunk.iter_mut() {
                    let outcome = custodian
                        .request(OP_PUT_GRID, body_ref)
                        .and_then(|(_op, reply)| {
                            if reply.as_slice() == [1u8] {
                                Ok(())
                            } else {
                                Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    "custodian rejected the grid (commitment mismatch)",
                                ))
                            }
                        });
                    if let Err(e) = outcome {
                        err = Some(e);
                        break;
                    }
                }
                err
            }));
        }
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_else(|_| {
                Some(io::Error::new(io::ErrorKind::Other, "publish worker panicked"))
            }))
            .collect()
    });
    committee.custodians = custodians;
    // Deterministic error preference: the first failure in replica order.
    for e in results.into_iter().flatten() {
        return Err(e);
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Light-client side
// ---------------------------------------------------------------------------

/// A light-client sampler over the serving network.
///
/// Holds one persistent connection per replica. Every drawn line is
/// fetched with replica failover: the replicas are rotated until one
/// serves a parseable attested line; a line counts as missing only when
/// *every* replica withholds it.
pub struct FibreSampler {
    replicas: Vec<NetCustodian>,
}

impl FibreSampler {
    /// Connect to every serving replica (HELLO round, like
    /// [`NetCommittee::connect`]).
    pub fn connect(addrs: &[SocketAddr]) -> io::Result<Self> {
        let replicas = addrs
            .iter()
            .map(|a| NetCustodian::connect(*a))
            .collect::<io::Result<Vec<_>>>()?;
        Ok(FibreSampler { replicas })
    }

    /// Run one light-client sampling session for the grid identified by
    /// `row_root`, verifying against `public`, with replica failover
    /// per fetch. Returns the full session report (rounds, tallies,
    /// peer scorecard, exact escape probability, verdict).
    pub fn sample_batch(
        &mut self,
        row_root: &[u8; 32],
        public: &ZodaPublic,
        params: &ZodaParams,
        session: &SessionConfig,
        rng: &mut ZodaRng,
    ) -> DasSessionReport {
        let mut oracle =
            FailoverOracle {
                replicas: &mut self.replicas,
                row_root: *row_root,
                cursor: 0,
            };
        run_attested_session(public, params, &mut [&mut oracle], session, rng)
    }
}

/// The logical single "peer" the session scores: internally a rotation
/// over all replicas with failover.
struct FailoverOracle<'a> {
    replicas: &'a mut [NetCustodian],
    row_root: [u8; 32],
    cursor: usize,
}

impl<'a> FailoverOracle<'a> {
    /// Fetch one attested line, rotating through the replicas until one
    /// serves it. Transport errors and unparseable replies are treated
    /// exactly like a withholding replica: try the next one.
    fn fetch(&mut self, is_row: bool, index: usize) -> Option<AttestedSample> {
        let op = if is_row { OP_SERVE_ROW } else { OP_SERVE_COL };
        let mut body = Vec::with_capacity(36);
        body.extend_from_slice(&self.row_root);
        body.extend_from_slice(&(index as u32).to_le_bytes());
        let n = self.replicas.len();
        if n == 0 {
            return None;
        }
        for k in 0..n {
            let replica = &mut self.replicas[(self.cursor + k) % n];
            let Ok((_op, reply)) = replica.request(op, &body) else {
                continue; // this replica did not serve (transport)
            };
            if reply.is_empty() {
                continue; // withheld / unknown grid
            }
            if let Some(sample) = de_sample(&reply) {
                self.cursor += 1; // rotate load across replicas
                return Some(sample);
            }
            // Malformed line: as bad as withholding; next replica.
        }
        None
    }
}

impl AttestedOracle for FailoverOracle<'_> {
    fn fetch_row_attested(&mut self, index: usize) -> Option<AttestedSample> {
        self.fetch(true, index)
    }
    fn fetch_column_attested(&mut self, index: usize) -> Option<AttestedSample> {
        self.fetch(false, index)
    }
    fn peer_id(&self) -> usize {
        0 // one logical peer (the failover rotation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::net::CustodianService;
    use crate::pipeline::Custodian;
    use crate::sampling::tensor_encode_chunks;
    use zoda_das::session::Verdict;

    fn services(n: usize) -> Vec<CustodianService> {
        (0..n)
            .map(|_| {
                CustodianService::spawn(Custodian::generate(), "127.0.0.1:0").expect("spawn")
            })
            .collect()
    }

    fn addrs_of(services: &[CustodianService]) -> Vec<SocketAddr> {
        services.iter().map(|s| s.local_addr()).collect()
    }

    fn seed(s: &str) -> [u8; 32] {
        let mut out = [0u8; 32];
        let b = s.as_bytes();
        out[..b.len().min(32)].copy_from_slice(&b[..b.len().min(32)]);
        out
    }

    fn payload(len: usize) -> Vec<u8> {
        let mut x = 0x1234_5678_9ABC_DEF0u64;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push((x >> 32) as u8);
        }
        out
    }

    fn default_session() -> SessionConfig {
        SessionConfig {
            target_miss: 2f64.powi(-40),
            batch: 16,
            max_samples: 512,
            custody_columns: Vec::new(),
        }
    }

    #[test]
    fn publish_then_sample_over_the_wire() {
        let services = services(4);
        let addrs = addrs_of(&services);
        let grids = tensor_encode_chunks(&payload(1024), 8, 8);
        assert!(grids.len() >= 2);

        let mut committee = NetCommittee::connect(&addrs).unwrap();
        for grid in grids.iter() {
            publish(grid, &mut committee).unwrap();
        }
        drop(committee);

        let mut sampler = FibreSampler::connect(&addrs).unwrap();
        let mut rng = ZodaRng::from_seed(seed("zoda-fibre-wire"));
        for grid in grids.iter() {
            let public = grid.public().expect("public").clone();
            let params = grid.params.clone();
            let report = sampler.sample_batch(
                &public.row_root,
                &public,
                &params,
                &default_session(),
                &mut rng,
            );
            assert_eq!(report.verdict, Verdict::Available);
            assert_eq!(report.rows.missing + report.columns.missing, 0);
        }
    }

    #[test]
    fn replica_failover_covers_one_withholding_custodian() {
        let services = services(4);
        let addrs = addrs_of(&services);
        let grid = TensorGrid::encode(&payload(512), 8, 8);
        let public = grid.public().expect("public").clone();

        let mut committee = NetCommittee::connect(&addrs).unwrap();
        publish(&grid, &mut committee).unwrap();
        drop(committee);

        // custodian 1 refuses every line for this grid from now on
        services[1].withhold(&public.row_root);

        let mut sampler = FibreSampler::connect(&addrs).unwrap();
        let mut rng = ZodaRng::from_seed(seed("zoda-fibre-failover"));
        let report = sampler.sample_batch(
            &public.row_root,
            &public,
            &grid.params,
            &default_session(),
            &mut rng,
        );
        assert_eq!(report.verdict, Verdict::Available);
        assert_eq!(
            report.rows.missing + report.columns.missing,
            0,
            "failover must make one withholding replica transparent"
        );
    }

    #[test]
    fn unknown_grid_is_missing_not_an_error() {
        let services = services(2);
        let addrs = addrs_of(&services);
        let grid = TensorGrid::encode(&payload(64), 4, 4);
        let public = grid.public().expect("public").clone();
        // never published: every fetch misses (withheld oracle shape),
        // tallies reflect it, and the session reports without error.
        // (A 4×4 grid is fully drawable within budget, so the verdict
        // alone is not the property under test here; the tallies are.)
        let mut sampler = FibreSampler::connect(&addrs).unwrap();
        let mut rng = ZodaRng::from_seed(seed("zoda-fibre-unpublished"));
        let report = sampler.sample_batch(
            &public.row_root,
            &public,
            &grid.params,
            &default_session(),
            &mut rng,
        );
        assert_eq!(report.rows.verified + report.columns.verified, 0);
        assert!(report.rows.missing + report.columns.missing > 0);
        assert_ne!(report.verdict, Verdict::Rejected);
    }
}
