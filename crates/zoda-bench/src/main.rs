//! zoda-bench: micro + real-world benchmarks for the whole DA stack.
//!
//! Run with `cargo run --release -p zoda-bench [-- <filter>]`.

use std::time::Instant;
use zoda_bls::pairing::{pairing, G2Prepared};
use zoda_core::{Matrix, ZodaParams};
use zoda_math::{FftDomain, Fr, PrimeField, ZodaRng};

struct Timed {
    name: String,
    ns: u128,
    note: String,
}

impl Timed {
    fn print(&self) {
        println!(
            "{:<58} {:>12.3} {:>10}   {}",
            self.name,
            self.ns as f64 / 1000.0,
            "µs",
            self.note
        );
    }
}

fn bench<T>(name: &str, note: &str, iters: usize, mut f: impl FnMut() -> T) -> Timed {
    // warmup
    let _ = f();
    let t0 = Instant::now();
    let mut last = None;
    for _ in 0..iters {
        last = Some(f());
    }
    std::hint::black_box(&last);
    let dt = t0.elapsed().as_nanos() / iters as u128;
    Timed {
        name: name.to_string(),
        ns: dt,
        note: format!("{} [{} iters]", note, iters),
    }
}

fn fmt_bytes(n: f64) -> String {
    if n > 1e9 {
        format!("{:.2} GB/s", n / 1e9)
    } else if n > 1e6 {
        format!("{:.2} MB/s", n / 1e6)
    } else {
        format!("{:.2} KB/s", n / 1e3)
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let filter = args.get(1).map(|s| s.as_str()).unwrap_or("");
    let mut results: Vec<Timed> = Vec::new();
    let mut rng = ZodaRng::from_seed(*b"zoda-bench-seed-0000000000000000");

    // ---------------- field + NTT ----------------
    if filter.is_empty() || filter == "math" {
        let mut x = rng.next_fr(false);
        let y = rng.next_fr(false);
        results.push(bench("Fr mul (Montgomery, 4 limbs)", "field core", 1_000_000, || {
            x = x * y;
            x
        }));
        let xs = rng.next_fr(false);
        results.push(bench("Fr invert (Fermat)", "batch-invert backbone", 500, || {
            xs.invert()
        }));
        for log in [12u32, 13] {
            let n = 1usize << log;
            let dom = FftDomain::<Fr>::new(n);
            let mut v: Vec<Fr> = (0..n).map(|_| rng.next_fr(false)).collect();
            results.push(bench(
                &format!("NTT size {}", n),
                &format!("{}/iter", fmt_bytes(n as f64 * 32.0 * 2.0)),
                200,
                || {
                    dom.fft_in_place(&mut v);
                    v[0]
                },
            ));
        }
    }

    // ---------------- BLS + pairing ----------------
    if filter.is_empty() || filter == "bls" {
        let g1 = zoda_bls::g1::G1Affine::generator();
        let g2 = zoda_bls::g2::G2Affine::generator();
        let sk = zoda_bls::SecretKey::from_seed(b"bench-key-000000000000000000000000");
        let msg = b"benchmark message";
        results.push(bench("G1 scalar mul (windowed, 255-bit)", "sign/pk path", 50, || {
            zoda_bls::g1::G1Projective::generator().mul_fr(&rng.next_fr(false))
        }));
        results.push(bench("BLS sign (hash_to_curve G2 + mul)", "ETH2 ciphersuite", 20, || {
            sk.sign(msg)
        }));
        let pk = sk.public_key();
        let sig = sk.sign(msg);
        results.push(bench("BLS verify (2 pairings)", "ETH2 ciphersuite", 10, || {
            zoda_bls::verify(&pk, msg, &sig)
        }));
        let g2p = G2Prepared::from(g2);
        results.push(bench("pairing e(g1, g2) (miller + final exp)", "fountain chain", 10, || {
            pairing(&g1, &g2)
        }));
        let _ = g2p;
    }

    // ---------------- GLV / endomorphism / batch verification ----------------
    if filter.is_empty() || filter == "glv" {
        use zoda_bls::g1::G1Projective;
        use zoda_bls::g2::G2Projective;
        let k = rng.next_fr(false);
        let p1 = G1Projective::generator().mul_fr(&k).to_affine();
        let q2 = G2Projective::generator().mul_fr(&k).to_affine();
        results.push(bench("G1 scalar mul (plain, 255-bit)", "reference path", 50, || {
            p1.to_projective().mul_fr(&k)
        }));
        results.push(bench("G1 scalar mul (GLV 2-dim)", "public points", 50, || {
            zoda_bls::endomorphism::mul_g1_public(&p1.to_projective(), &k)
        }));
        results.push(bench("G2 scalar mul (plain, 255-bit)", "reference path", 20, || {
            q2.to_projective().mul_fr(&k)
        }));
        results.push(bench("G2 scalar mul (GLV 2-dim)", "public points", 20, || {
            zoda_bls::endomorphism::mul_g2_public(&q2.to_projective(), &k)
        }));
        results.push(bench("hash_to_curve G2 (psi-chain cofactor)", "RFC 9380 RO suite", 50, || {
            zoda_bls::hash::hash_to_curve_g2(b"glv bench message", zoda_bls::sig::DST)
        }));
        // batched h2c: complex-method sqrt + Montgomery batch inversion
        let hmsgs: Vec<Vec<u8>> = (0..128usize)
            .map(|i| format!("glv bench message {}", i).into_bytes())
            .collect();
        results.push(bench("hash_to_curve G2 x128 (batched)", "per message; batch sqrt+inv", 2, || {
            zoda_bls::hash::hash_to_curve_g2_batch(&hmsgs, zoda_bls::sig::DST)
        }));
        // G1 subgroup checks at the verify_cell_kzg_proof_batch scale
        let pts: Vec<zoda_bls::g1::G1Affine> = (0..129usize)
            .map(|i| G1Projective::generator().mul_limbs(&[(i + 1) as u64, 0x9e37, 0, 0]).to_affine())
            .collect();
        results.push(bench("G1 subgroup check x129 (individual)", "pre-v1.3 path", 3, || {
            pts.iter().all(|p| zoda_bls::endomorphism::subgroup_check_g1(p))
        }));
        results.push(bench("G1 subgroup check x129 (batched MSM)", "edas verify path", 20, || {
            zoda_kzg::eip4844::batch_subgroup_check_g1(&pts)
        }));
        // batch BLS verification
        let items: Vec<(zoda_bls::PublicKey, Vec<u8>, zoda_bls::Signature)> = (0..16usize)
            .map(|i| {
                let sk = zoda_bls::SecretKey::from_seed(format!("glv bench key {}", i).as_bytes());
                let pk = sk.public_key();
                let msg = format!("glv bench message {}", i).into_bytes();
                let sig = sk.sign(&msg);
                (pk, msg, sig)
            })
            .collect();
        let refs: Vec<(&zoda_bls::PublicKey, &[u8], &zoda_bls::Signature)> = items
            .iter()
            .map(|(p, m, s)| (p, m.as_slice(), s))
            .collect();
        results.push(bench("BLS verify x16 (individual)", "reference", 2, || {
            refs.iter().all(|(p, m, s)| zoda_bls::verify(p, m, s))
        }));
        results.push(bench("BLS verify_batch x16", "1 final exp amortised", 3, || {
            zoda_bls::verify_batch(&refs)
        }));
        results.push(bench("BLS verify_batch_strict x16", "batch subgroup + GLV", 3, || {
            zoda_bls::verify_batch_strict(&refs)
        }));
    }

    // ---------------- EigenDA-style batch pipeline throughput ----------------
    if filter.is_empty() || filter == "eigenda" {
        println!("building KZG test setup (4096-point, deterministic tau)…");
        let t0 = Instant::now();
        let setup = zoda_kzg::srs::Setup::from_seed_for_testing(*b"bench-eigenda-tau-00000000000000");
        println!("  setup built in {:.1} ms", t0.elapsed().as_secs_f64() * 1000.0);
        const NBLOBS: usize = 8; // 1 MiB batch (EigenDA-style operator duty)
        let mut blobs: Vec<Vec<u8>> = Vec::with_capacity(NBLOBS);
        for _ in 0..NBLOBS {
            let mut b = vec![0u8; 131072];
            rng.next_bytes(&mut b);
            for chunk in b.chunks_exact_mut(32) {
                chunk[0] &= 0x3f;
            }
            blobs.push(b);
        }
        // commit phase
        let t0 = Instant::now();
        let comms: Vec<[u8; 48]> = blobs
            .iter()
            .map(|b| zoda_kzg::eip4844::blob_to_kzg_commitment(b, &setup).unwrap())
            .collect();
        let commit_s = t0.elapsed().as_secs_f64();
        // extend + FK20 prove phase
        let t0 = Instant::now();
        let mut all_cells: Vec<zoda_edas::Cell> = Vec::with_capacity(NBLOBS * 128);
        let mut all_proofs: Vec<[u8; 48]> = Vec::with_capacity(NBLOBS * 128);
        let mut all_indices: Vec<u64> = Vec::with_capacity(NBLOBS * 128);
        let mut all_comms: Vec<&[u8]> = Vec::with_capacity(NBLOBS * 128);
        for (i, b) in blobs.iter().enumerate() {
            let (cells, proofs) = zoda_edas::compute_cells_and_kzg_proofs(b, &setup).unwrap();
            for (ci, (cell, proof)) in cells.into_iter().zip(proofs.into_iter()).enumerate() {
                all_cells.push(cell);
                all_proofs.push(proof);
                all_indices.push(ci as u64);
                all_comms.push(&comms[i]);
            }
        }
        let prove_s = t0.elapsed().as_secs_f64();
        // batch verify phase (attester duty)
        let t0 = Instant::now();
        let proof_refs: Vec<&[u8]> = all_proofs.iter().map(|p| p.as_slice()).collect();
        let ok = zoda_edas::verify_cell_kzg_proof_batch(
            &all_comms,
            &all_indices,
            &all_cells,
            &proof_refs,
            &setup,
        )
        .unwrap();
        let verify_s = t0.elapsed().as_secs_f64();
        assert!(ok, "eigenda pipeline verification failed");
        let total_s = commit_s + prove_s + verify_s;
        let mib = (NBLOBS as f64) * 131072.0 / 1_048_576.0;
        println!();
        println!("  EigenDA-style batch pipeline ({} blobs, {:.0} MiB):", NBLOBS, mib);
        println!("    commit (blob->KZG)        {:>8.1} ms   {:.2} MB/s", commit_s * 1e3, mib * 1_048_576.0 / commit_s / 1e6);
        println!("    extend + FK20 prove       {:>8.1} ms   {:.2} MB/s", prove_s * 1e3, mib * 1_048_576.0 / prove_s / 1e6);
        println!("    batch verify ({} cells) {:>8.1} ms   {:.2} MB/s", all_cells.len(), verify_s * 1e3, mib * 1_048_576.0 / verify_s / 1e6);
        println!("    end-to-end                {:>8.1} ms   {:.2} MB/s", total_s * 1e3, mib * 1_048_576.0 / total_s / 1e6);
        results.push(Timed {
            name: format!("eigenda pipeline ({} blobs e2e)", NBLOBS),
            ns: (total_s * 1e9) as u128,
            note: format!("{:.2} MB/s end-to-end", mib * 1_048_576.0 / total_s / 1e6),
        });
    }

    // ---------------- KZG / EIP-4844 ----------------
    if filter.is_empty() || filter == "kzg" {
        println!("building KZG test setup (4096-point, deterministic tau)…");
        let t0 = Instant::now();
        let setup = zoda_kzg::srs::Setup::from_seed_for_testing(*b"bench-kzg-tau-000000000000000000");
        println!("  setup built in {:.1} ms", t0.elapsed().as_secs_f64() * 1000.0);
        let mut blob = [0u8; 131072];
        rng.next_bytes(&mut blob);
        for chunk in blob.chunks_exact_mut(32) {
            chunk[0] &= 0x3f;
        }
        let mut x = rng.next_fr(false);
        results.push(bench("blob_to_kzg_commitment (4096 MSM)", "EIP-4844 hot path", 20, || {
            zoda_kzg::eip4844::blob_to_kzg_commitment(&blob, &setup)
        }));
        let comm = zoda_kzg::eip4844::blob_to_kzg_commitment(&blob, &setup).unwrap();
        results.push(bench("compute_kzg_proof", "quotient + MSM", 20, || {
            let le = x.to_le_bytes();
            let mut z = [0u8; 32]; // z is I2OSP'd big-endian
            for i in 0..32 {
                z[i] = le[31 - i];
            }
            x = x + Fr::ONE;
            zoda_kzg::eip4844::compute_kzg_proof(&blob, &z, &setup)
        }));
        let z = {
            let mut t = [0u8; 32];
            t[31] = 7;
            t
        };
        let (proof, y) = zoda_kzg::eip4844::compute_kzg_proof(&blob, &z, &setup).unwrap();
        results.push(bench("verify_kzg_proof (single)", "2 pairings", 20, || {
            zoda_kzg::eip4844::verify_kzg_proof(&comm, &z, &y, &proof, &setup)
        }));
        // batch
        let mut blobs = Vec::new();
        for i in 0..6 {
            let mut b = [0u8; 131072];
            rng.next_bytes(&mut b);
            for chunk in b.chunks_exact_mut(32) {
                chunk[0] &= 0x3f;
            }
            blobs.push(b);
            let _ = i;
        }
        let comms: Vec<_> = blobs
            .iter()
            .map(|b| zoda_kzg::eip4844::blob_to_kzg_commitment(b, &setup).unwrap())
            .collect();
        let proofs: Vec<_> = blobs
            .iter()
            .zip(comms.iter())
            .map(|(b, c)| zoda_kzg::eip4844::compute_blob_kzg_proof(b, c, &setup).unwrap())
            .collect();
        let bl: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let cl: Vec<&[u8]> = comms.iter().map(|c| c.as_slice()).collect();
        let pl: Vec<&[u8]> = proofs.iter().map(|p| p.as_slice()).collect();
        results.push(bench("verify_blob_kzg_proof_batch (6 blobs)", "3 MSM + 1 pairing", 10, || {
            zoda_kzg::eip4844::verify_blob_kzg_proof_batch(&bl, &cl, &pl, &setup)
        }));
    }

    // ---------------- EIP-7594 cells + FK20 ----------------
    if filter.is_empty() || filter == "edas" {
        println!("building EDAS setup…");
        let setup = zoda_kzg::srs::Setup::from_seed_for_testing(*b"bench-edas-tau-00000000000000000");
        let mut blob = [0u8; 131072];
        rng.next_bytes(&mut blob);
        for chunk in blob.chunks_exact_mut(32) {
            chunk[0] &= 0x3f;
        }
        results.push(bench("compute_cells (FFT 8192 + BRP)", "EIP-7594 extension", 20, || {
            zoda_edas::compute_cells(&blob, &setup)
        }));
        results.push(bench("compute_cells_and_kzg_proofs (FK20)", "128 cell proofs, O(n log n)", 5, || {
            zoda_edas::compute_cells_and_kzg_proofs(&blob, &setup)
        }));
        let (cells, proofs) = zoda_edas::compute_cells_and_kzg_proofs(&blob, &setup).unwrap();
        let comm = zoda_kzg::eip4844::blob_to_kzg_commitment(&blob, &setup).unwrap();
        let idx: Vec<u64> = (0..128).collect();
        let cr: Vec<&[u8]> = idx.iter().map(|_| comm.as_slice()).collect();
        let pr: Vec<&[u8]> = proofs.iter().map(|p| p.as_slice()).collect();
        results.push(bench("verify_cell_kzg_proof_batch (128 cells)", "1 pairing amortised", 5, || {
            zoda_edas::verify_cell_kzg_proof_batch(&cr, &idx, &cells, &pr, &setup)
        }));
        let keep_idx: Vec<u64> = (0..64).collect();
        let keep: Vec<[u8; 2048]> = keep_idx.iter().map(|&i| cells[i as usize]).collect();
        results.push(bench("recover_cells_and_kzg_proofs (from 64)", "erasure decode + FK20", 3, || {
            zoda_edas::recover_cells_and_kzg_proofs(&keep_idx, &keep, &setup)
        }));
    }

    // ---------------- ZODA tensor core ----------------
    if filter.is_empty() || filter == "core" {
        for (m, k) in [(16usize, 16usize), (64, 64)] {
            let mut data = vec![Fr::zero(); m * k];
            for x in data.iter_mut() {
                *x = rng.next_fr(false);
            }
            let grid = Matrix::from_row_major(m, k, data);
            let params = ZodaParams::new(m, k);
            results.push(bench(
                &format!("ZODA commit ({}x{} grid, full encode)", m, k),
                "2x NTT passes + Merkle + FS",
                5,
                || params.commit(&grid),
            ));
            let prover = params.commit(&grid);
            let public = prover.public_params();
            let row = prover.matrix.row(3);
            results.push(bench(
                &format!("ZODA verify row sample ({}x{})", m, k),
                "O(2k) inner product",
                100,
                || zoda_core::verify_row_sample(&public, 3, &row),
            ));
        }
        // reconstruction from half
        let (m, k) = (32usize, 32usize);
        let mut data = vec![Fr::zero(); m * k];
        for x in data.iter_mut() {
            *x = rng.next_fr(false);
        }
        let grid = Matrix::from_row_major(m, k, data);
        let params = ZodaParams::new(m, k);
        let prover = params.commit(&grid);
        let public = prover.public_params();
        let kept: Vec<usize> = (0..k).collect();
        results.push(bench(
            &format!("ZODA reconstruct from {} cols ({}x{})", k, m, k),
            "per-row interpolation",
            3,
            || zoda_core::reconstruct(&public, &kept, &prover.matrix),
        ));
    }

    // ---------------- 2D erasure coding + DAS deep dive ----------------
    if filter.is_empty() || filter == "das2d" {
        // RS vector encode across the FFT-path sizes
        for log in [7u32, 9, 11] {
            let n = 1usize << log;
            let domain = FftDomain::<Fr>::new(2 * n);
            let data: Vec<Fr> = (0..n).map(|_| rng.next_fr(false)).collect();
            let mb = (n * 32 * 2) as f64;
            results.push(bench(
                &format!("rs_encode_vector n={}", n),
                "O(n log n) FFT interpolation",
                20,
                || zoda_core::encode::rs_encode_vector(&data, &domain),
            ));
            let last = results.last().unwrap();
            println!(
                "    -> rs_encode_vector n={} throughput: {}",
                n,
                fmt_bytes(mb / (last.ns as f64 / 1e9))
            );
        }
        // schoolbook vs FFT at n = 1024 (the optimization this session)
        {
            let n = 1024usize;
            let data: Vec<Fr> = (0..n).map(|_| rng.next_fr(false)).collect();
            let enc = zoda_core::encode::geometric_encoder_public(n);
            results.push(bench(
                "interp n=1024 [schoolbook O(n^2)]",
                "power sums + correlation loops",
                3,
                || enc.interpolate_fast(&data),
            ));
            results.push(bench(
                "interp n=1024 [FFT O(n log n)]",
                "3 size-2n transforms",
                20,
                || enc.interpolate_fft(&data),
            ));
        }
        // transpose
        {
            let n = 256usize;
            let data: Vec<Fr> = (0..n * n).map(|_| rng.next_fr(false)).collect();
            let m = Matrix::from_row_major(n, n, data);
            results.push(bench(
                &format!("Matrix transpose {}x{}", n, n),
                "blocked, parallel",
                20,
                || m.transpose(),
            ));
        }
        // 2D scattered-erasure reconstruction
        {
            let (m, k) = (32usize, 32usize);
            let mut data = vec![Fr::zero(); m * k];
            for x in data.iter_mut() {
                *x = rng.next_fr(false);
            }
            let grid = Matrix::from_row_major(m, k, data);
            let params = ZodaParams::new(m, k);
            let prover = params.commit(&grid);
            let public = prover.public_params();
            let mut rng2 = ZodaRng::from_seed(*b"das2d-bench-seed-000000000000000");
            let mut erased = Vec::new();
            for r in 0..64 {
                for c in 0..64 {
                    if rng2.next_u64() % 10 < 6 {
                        erased.push((r, c));
                    }
                }
            }
            results.push(bench(
                "reconstruct_2d 64x64 (60% cells erased)",
                "row/col fixpoint + full verify",
                3,
                || {
                    let mut partial = zoda_core::PartialGrid::with_erasures(&prover.matrix, &erased);
                    zoda_core::reconstruct_2d(&mut partial, &params, &public)
                },
            ));
        }
        // attested multi-peer session (16x16 grid)
        {
            let (m, k) = (16usize, 16usize);
            let mut data = vec![Fr::zero(); m * k];
            for x in data.iter_mut() {
                *x = rng.next_fr(false);
            }
            let grid = Matrix::from_row_major(m, k, data);
            let params = ZodaParams::new(m, k);
            let prover = params.commit(&grid);
            let public = prover.public_params();
            results.push(bench(
                "attested DAS session 16x16 (1 peer)",
                "projection + Merkle, adaptive rounds",
                5,
                || {
                    let mut oracle = zoda_das::ProverOracle::honest(&prover);
                    let mut peers: [&mut dyn zoda_das::AttestedOracle; 1] = [&mut oracle];
                    let mut r = ZodaRng::from_seed(*b"das2d-sess-seed-0000000000000000");
                    zoda_das::run_attested_session(
                        &public,
                        &params,
                        &mut peers,
                        &zoda_das::SessionConfig::default(),
                        &mut r,
                    )
                },
            ));
        }
        // archival: custody ingest + reconstruct + serialize
        {
            let (m, k) = (32usize, 32usize);
            let mut data = vec![Fr::zero(); m * k];
            for x in data.iter_mut() {
                *x = rng.next_fr(false);
            }
            let grid = Matrix::from_row_major(m, k, data);
            let params = ZodaParams::new(m, k);
            let prover = params.commit(&grid);
            let public = prover.public_params();
            results.push(bench(
                "custody put_column_verified 32x32",
                "projection check + store",
                200,
                || {
                    let mut c = zoda_archival::GridCustody::new(
                        [1u8; 32],
                        1,
                        ZodaParams::new(m, k),
                        public.clone(),
                    );
                    c.put_column_verified(0, prover.matrix.col(0)).unwrap();
                    c
                },
            ));
            results.push(bench(
                "custody try_reconstruct 32x32 (k cols)",
                "fixpoint decode + persist + verify",
                3,
                || {
                    let mut c = zoda_archival::GridCustody::new(
                        [1u8; 32],
                        1,
                        ZodaParams::new(m, k),
                        public.clone(),
                    );
                    for i in 0..k {
                        c.put_column_verified(i, prover.matrix.col(i)).unwrap();
                    }
                    c.try_reconstruct().unwrap()
                },
            ));
        }
    }

    // ---------------- post-quantum lattice ----------------
    if filter.is_empty() || filter == "pq" {
        for params in [
            zoda_pq::PqParams::fast(),
            zoda_pq::PqParams::nist_l1(),
        ] {
            let deg = 4 * params.n;
            let poly: Vec<zoda_math::Fq> =
                (0..deg).map(|_| zoda_math::Fq(rng.next_below(zoda_pq::rq::Q as u64) as u32)).collect();
            let note = format!("n={}, {} chunks", params.n, (deg + params.n - 1) / params.n);
            results.push(bench(
                &format!("PQ commit [{}]", params.level),
                &format!("MLWE commit; {}", note),
                10,
                || {
                    let mut r = ZodaRng::from_seed(*b"pq-bench-seed-000000000000000000");
                    zoda_pq::LatticePcs::commit(&params, &poly, &mut r).0
                },
            ));
            let (com, key) = {
                let mut r = ZodaRng::from_seed(*b"pq-bench-seed-000000000000000000");
                zoda_pq::LatticePcs::commit(&params, &poly, &mut r)
            };
            let zeta = zoda_pq::ring_point_from_seed(b"bench-point", params.n);
            let v = zoda_pq::LatticePcs::eval_at_ring(&poly, &zeta);
            results.push(bench(
                &format!("PQ open [{}]", params.level),
                &format!("sigma-protocol + FS; {}", note),
                5,
                || {
                    let mut r = ZodaRng::from_seed(*b"pq-open-seed-0000000000000000000");
                    zoda_pq::LatticePcs::open(&params, &key, &zeta, &v, &mut r)
                },
            ));
            let mut r = ZodaRng::from_seed(*b"pq-open-seed-0000000000000000000");
            let proof = zoda_pq::LatticePcs::open(&params, &key, &zeta, &v, &mut r);
            results.push(bench(
                &format!("PQ verify [{}]", params.level),
                &format!("2 equations; {}", note),
                10,
                || zoda_pq::LatticePcs::verify(&params, &com, &zeta, &v, &proof),
            ));
        }
    }

    // ---------------- v1.4: mainnet EigenDA pipeline throughput ----------------
    if filter.is_empty() || filter == "throughput" {
        use zoda_edas::pipeline::{DisperserPipeline, EigenDaConfig, RetrieverPipeline};
        let cores = std::thread::available_parallelism().map(|c| c.get()).unwrap_or(1);
        println!("EigenDA mainnet pipeline throughput ({} cores)", cores);
        // real mainnet configuration; the real mainnet ceremony SRS when
        // the fetch script has been run, the deterministic test tau
        // otherwise (benchmarked identically — the SRS content does not
        // change MSM costs)
        let cfg = EigenDaConfig::from_toml_file(std::path::Path::new(
            "config/eigenda/mainnet.toml",
        ))
        .unwrap_or_else(|_| EigenDaConfig::default());
        let setup_path = std::path::Path::new("spec-vectors/trusted_setup.txt");
        let (setup, srs_note) = if setup_path.exists() {
            println!("  loading REAL mainnet ceremony trusted setup…");
            let t0 = Instant::now();
            let s = zoda_kzg::srs::Setup::load_file(setup_path).expect("mainnet SRS loads");
            println!(
                "  setup loaded + verified in {:.0} ms",
                t0.elapsed().as_secs_f64() * 1e3
            );
            (s, "mainnet ceremony SRS")
        } else {
            println!("  (spec-vectors/trusted_setup.txt absent — deterministic test tau)");
            (
                zoda_kzg::srs::Setup::from_seed_for_testing(
                    *b"bench-throughput-tau-00000000000",
                ),
                "deterministic test tau",
            )
        };
        let disperser = DisperserPipeline::new(cfg.clone(), &setup);
        let retriever = RetrieverPipeline::new(cfg.clone(), &setup);

        // one EigenDA v1 mainnet blob = 2 MiB = 16 zoda cell-blobs;
        // benchmark 16 and 64 payload blobs (2 and 8 MiB)
        for nblobs in [16usize, 64] {
            let mut blobs: Vec<Vec<u8>> = Vec::with_capacity(nblobs);
            for _ in 0..nblobs {
                let mut b = vec![0u8; 131072];
                rng.next_bytes(&mut b);
                for chunk in b.chunks_exact_mut(32) {
                    chunk[0] &= 0x3f;
                }
                blobs.push(b);
            }
            let mib = nblobs as f64 / 8.0;
            let bytes = nblobs as f64 * 131072.0;
            let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();

            // disperser: commit + extend + FK20 prove (internal core-level
            // parallelism; blobs processed sequentially)
            let (dispersals, timings) = disperser.disperse_batch(&refs).unwrap();
            let commit = &timings[0];
            let prove = &timings[1];
            let total = &timings[2];

            // operator: batch verify every cell of the batch
            let mut cells: Vec<zoda_edas::Cell> = Vec::with_capacity(nblobs * 128);
            let mut proofs: Vec<[u8; 48]> = Vec::with_capacity(nblobs * 128);
            let mut idx: Vec<u64> = Vec::with_capacity(nblobs * 128);
            let mut comms: Vec<[u8; 48]> = Vec::with_capacity(nblobs * 128);
            for d in &dispersals {
                comms.extend(std::iter::repeat(d.commitment).take(128));
                cells.extend_from_slice(&d.cells);
                proofs.extend_from_slice(&d.proofs);
                idx.extend((0..128u64).map(|i| i));
            }
            let t0 = Instant::now();
            let ok = retriever.verify_cells(&comms, &cells, &proofs, &idx).unwrap();
            let verify = t0.elapsed().as_secs_f64();
            assert!(ok, "throughput pipeline verification failed");

            // custody: reconstruction of every blob from its custody half,
            // threaded across blobs (per-blob recovery is serial)
            let t0 = Instant::now();
            let recovered: Vec<usize> = {
                let halves: Vec<Vec<zoda_edas::Cell>> = cells
                    .chunks(128)
                    .map(|c| c.iter().step_by(2).copied().collect())
                    .collect();
                let half_idx: Vec<u64> = (0..64u64).map(|i| i * 2).collect();
                let retriever_ref = &retriever;
                let half_idx_ref = &half_idx;
                std::thread::scope(|scope| {
                    let handles: Vec<_> = halves
                        .chunks(cores.max(1))
                        .map(|h| {
                            scope.spawn(move || {
                                h.iter()
                                    .map(|half| {
                                        retriever_ref
                                            .recover(half, half_idx_ref)
                                            .map(|(c, _)| c.len())
                                            .unwrap_or(0)
                                    })
                                    .collect::<Vec<usize>>()
                            })
                        })
                        .collect();
                    handles
                        .into_iter()
                        .flat_map(|h| h.join().unwrap())
                        .collect()
                })
            };
            let rec_secs = t0.elapsed().as_secs_f64();
            assert!(
                recovered.iter().all(|n| *n == 128),
                "recovery returned wrong cell counts"
            );

            let e2e_secs = total.secs + verify;
            let node_secs = verify + rec_secs;
            println!(
                "  {} x 128 KiB payloads ({:.0} MiB, {}):",
                nblobs, mib, srs_note
            );
            println!(
                "    commit (blob -> KZG)      {:>8.1} ms   {:>7.2} MB/s",
                commit.secs * 1e3,
                commit.mb_per_s()
            );
            println!(
                "    extend + FK20 prove       {:>8.1} ms   {:>7.2} MB/s",
                prove.secs * 1e3,
                prove.mb_per_s()
            );
            println!(
                "    batch verify ({} cells) {:>8.1} ms   {:>7.2} MB/s",
                cells.len(),
                verify * 1e3,
                bytes / verify / 1e6
            );
            println!(
                "    custody reconstruct (50%) {:>7.1} ms   {:>7.2} MB/s",
                rec_secs * 1e3,
                bytes / rec_secs / 1e6
            );
            println!(
                "    disperser e2e             {:>8.1} ms   {:>7.2} MB/s",
                total.secs * 1e3,
                total.mb_per_s()
            );
            println!(
                "    node e2e (verify+recover) {:>7.1} ms   {:>7.2} MB/s",
                node_secs * 1e3,
                bytes / node_secs / 1e6
            );
            println!(
                "    full e2e (commit+prove+verify) {:.1} ms  {:.2} MB/s",
                e2e_secs * 1e3,
                bytes / e2e_secs / 1e6
            );
            results.push(Timed {
                name: format!("mainnet disperser e2e ({}x128KiB)", nblobs),
                ns: (total.secs * 1e9) as u128,
                note: format!("{:.2} MB/s", total.mb_per_s()),
            });
            results.push(Timed {
                name: format!("mainnet node e2e ({}x128KiB)", nblobs),
                ns: (node_secs * 1e9) as u128,
                note: format!("{:.2} MB/s", bytes / node_secs / 1e6),
            });
        }
    }

    // ---------------- settlement DA: AVX-512 RS + standardized PQ ----------------
    if filter.is_empty() || filter == "settlement" {
        use zoda_settlement::avx512;
        use zoda_settlement::field;
        use zoda_settlement::pipeline::{
            collect_certificates, distribute, verify_availability, Custodian, SettlementBatch,
            ShardedBatch,
        };
        use zoda_settlement::rs::{decode as rs_decode, encode as rs_encode, RsConfig};

        println!();
        println!("-- settlement DA -- kernel: {}", avx512::kernel_name());

        // 16-lane kernel throughput: 1 MiB of field elements
        let elems = 1 << 20; // 1 Mi of u32 = 4 MiB
        let mut src = vec![0u32; elems];
        let mut acc = vec![0u32; elems];
        for i in 0..elems {
            src[i] = ((i as u64 * 2654435761 + 7) % field::P as u64) as u32;
            acc[i] = ((i as u64 * 40503 + 3) % field::P as u64) as u32;
        }
        let coef = 0x5A5A_5A5A_u32 % field::P;
        results.push(bench(
            "madd_vec 4MiB (16-lane dispatch)",
            "GF(2^31-1) kernel",
            20,
            || {
                avx512::madd_vec(&src, &mut acc, coef);
                acc[0]
            },
        ));
        let mut acc2 = vec![0u32; elems];
        for i in 0..elems {
            acc2[i] = ((i as u64 * 40503 + 3) % field::P as u64) as u32;
        }
        results.push(bench(
            "madd_vec 4MiB (scalar reference)",
            "speedup baseline",
            3,
            || {
                for i in 0..elems {
                    acc2[i] = field::madd(acc2[i], coef, src[i]);
                }
                acc2[0]
            },
        ));

        // RS encode / decode at three production configs
        let mut payload_seed = 12345u64;
        let mut next_byte = || {
            payload_seed ^= payload_seed << 13;
            payload_seed ^= payload_seed >> 7;
            payload_seed ^= payload_seed << 17;
            (payload_seed >> 32) as u8
        };
        for &(k, n, payload_kb) in
            &[(16usize, 32usize, 256usize), (32, 64, 1024), (64, 128, 1024)]
        {
            let payload: Vec<u8> = (0..payload_kb * 1024).map(|_| next_byte()).collect();
            let batch = SettlementBatch::new(payload.clone());
            let cfg = RsConfig::new(k, n);
            let sharded = ShardedBatch::encode(&batch, cfg);
            let data_mb = payload.len() as f64 / 1e6;
            let parity_mb = data_mb * (n - k) as f64 / k as f64;
            results.push(Timed {
                name: format!("RS encode k={} n={} ({}KB)", k, n, payload_kb),
                ns: 0,
                note: String::new(),
            });
            // re-time precisely
            let t0 = Instant::now();
            let iters = 5;
            for _ in 0..iters {
                let _ = ShardedBatch::encode(&batch, cfg);
            }
            let dt = t0.elapsed().as_secs_f64() / iters as f64;
            results.pop();
            results.push(Timed {
                name: format!("RS encode k={} n={} ({}KB)", k, n, payload_kb),
                ns: (dt * 1e9) as u128,
                note: format!(
                    "{:.2} MB/s data, {:.2} MB/s encoded [{} iters]",
                    data_mb / dt,
                    (data_mb + parity_mb) / dt,
                    iters
                ),
            });
            // decode: keep only the last k shards (all parity + tail)
            let present: Vec<(usize, Vec<u8>)> = (n - k..n)
                .map(|i| (i, sharded.shard_bytes[i].clone()))
                .collect();
            let t0 = Instant::now();
            let iters = 3;
            let mut ok = true;
            for _ in 0..iters {
                ok = ok && sharded.recover(&present) == Some(payload.clone());
            }
            let dt = t0.elapsed().as_secs_f64() / iters as f64;
            assert!(ok, "recovery failed for k={} n={}", k, n);
            results.push(Timed {
                name: format!("RS decode k={} n={} ({}KB)", k, n, payload_kb),
                ns: (dt * 1e9) as u128,
                note: format!("{:.2} MB/s data [{} iters]", data_mb / dt, iters),
            });
            let _ = rs_encode;
            let _ = rs_decode;
        }

        // standardized PQ primitives
        use zoda_stdpq::hashsign::AnchorSigner;
        use zoda_stdpq::identity::NodeIdentity;
        use zoda_stdpq::seal::{self, CustodianKeys};

        let id = NodeIdentity::generate();
        let msg = b"custody attestation benchmark payload 0123456789";
        results.push(bench("ML-DSA-65 sign (deterministic)", "FIPS 204 / ml-dsa crate", 50, || {
            id.sign("bench", msg)
        }));
        let pk = id.public_key();
        let sig = id.sign("bench", msg);
        results.push(bench("ML-DSA-65 verify", "FIPS 204 / ml-dsa crate", 100, || {
            zoda_stdpq::identity::verify(&pk, "bench", msg, &sig)
        }));

        let keys = CustodianKeys::generate();
        let body: Vec<u8> = (0..131072).map(|_| next_byte()).collect();
        let aad = b"bench;aad";
        results.push(bench(
            "ML-KEM-768 encaps + SHAKE KDF + ChaCha20-Poly1305 seal (128KiB)",
            "FIPS 203 + 202 + RFC 8439",
            20,
            || {
                seal::seal(&keys.encapsulation_key, &body, aad).unwrap();
            },
        ));
        let sealed = seal::seal(&keys.encapsulation_key, &body, aad).unwrap();
        results.push(bench(
            "ML-KEM-768 decaps + ChaCha20-Poly1305 open (128KiB)",
            "FIPS 203 + RFC 8439",
            20,
            || {
                seal::open(&keys.seed, &sealed, aad).unwrap()
            },
        ));

        // SLH-DSA anchor (hash-based, long-term settlement roots)
        let anchor = AnchorSigner::generate();
        let root = [7u8; 32];
        results.push(bench("SLH-DSA-128s sign anchor", "FIPS 205 / slh-dsa crate", 3, || {
            anchor.sign("settlement-anchor/v1", &root)
        }));
        let apk = anchor.public_key();
        let asig = anchor.sign("settlement-anchor/v1", &root);
        results.push(bench("SLH-DSA-128s verify anchor", "FIPS 205 / slh-dsa crate", 10, || {
            zoda_stdpq::hashsign::verify(&apk, "settlement-anchor/v1", &root, &asig)
        }));

        // end-to-end settlement distribution round (256 KiB, k=16, n=32, 32 custodians)
        let payload: Vec<u8> = (0..256 * 1024).map(|_| next_byte()).collect();
        let batch = SettlementBatch::new(payload.clone());
        let sharded = ShardedBatch::encode(&batch, RsConfig::new(16, 32));
        let custodians: Vec<Custodian> = (0..32).map(|_| Custodian::generate()).collect();
        let t0 = Instant::now();
        let dist = distribute(&sharded, &custodians).unwrap();
        let mut opened: Vec<Option<Vec<u8>>> = Vec::with_capacity(32);
        for (i, c) in custodians.iter().enumerate() {
            let mut aad = Vec::with_capacity(40);
            aad.extend_from_slice(&sharded.batch_id);
            aad.extend_from_slice(&(i as u32).to_le_bytes());
            aad.extend_from_slice(&sharded.merkle_root);
            opened.push(c.open_sealed(&dist.sealed[i], &aad).ok());
        }
        let certs = collect_certificates(&sharded, &custodians, &opened);
        let quorum = verify_availability(&certs, 16).unwrap();
        let present: Vec<(usize, Vec<u8>)> = (16..32)
            .map(|i| (i, opened[i].clone().unwrap()))
            .collect();
        let recovered = sharded.recover(&present).unwrap();
        assert_eq!(recovered, payload);
        assert_eq!(quorum.signers, 32);
        let dt = t0.elapsed().as_secs_f64();
        results.push(Timed {
            name: "e2e settlement round (256KiB, k16n32, 32 custodians)".to_string(),
            ns: (dt * 1e9) as u128,
            note: format!(
                "{:.2} MB/s incl. 32x seal+open+attest+quorum+recover",
                payload.len() as f64 / 1e6 / dt
            ),
        });
    }

    // ---------------- node settlement loop (parallel committee + anchor cadence) ----------------
    if filter.is_empty() || filter == "settle-loop" {
        use zoda_settlement::node::{
            run_settlement_loop, SettlementLoop, SettlementLoopConfig, TensorSamplingConfig,
        };
        use zoda_settlement::parallel::{
            collect_certificates_parallel, distribute_parallel, open_all_parallel,
        };
        use zoda_settlement::rs::RsConfig;
        use zoda_settlement::{Custodian, SettlementBatch, ShardedBatch};

        let batches: usize = std::env::var("ZB_SETTLE_BATCHES")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(8);
        let payload_len: usize = 128 * 1024; // one blob-equivalent per batch

        let mut seed = 987654321u64;
        let mut next_byte = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 32) as u8
        };
        let payloads: Vec<Vec<u8>> = (0..batches)
            .map(|_| (0..payload_len).map(|_| next_byte()).collect())
            .collect();
        let committee: Vec<Custodian> = (0..32).map(|_| Custodian::generate()).collect();

        let settle_only: bool = std::env::var("ZB_SETTLE_ONLY")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(false);

        if settle_only {
            // continuous-consumer mode: exactly one parallel-loop run, no
            // ladders or comparison loops — for concurrent push-to-ceiling
            // runs alongside a live L2 (ZB_SETTLE_BATCHES per iteration).
            let cfg = SettlementLoopConfig {
                rs: RsConfig::new(16, 32),
                committee: 32,
                threshold: 22,
                anchor_cadence: 64,
                anchor_scheme: zoda_settlement::AnchorScheme::WotsC,
                threads: 0,
                sampling: None,
            };
            let (summary, _) = run_settlement_loop(payloads, cfg);
            results.push(Timed {
                name: "settle-only parallel loop (128KiB/batch)".to_string(),
                ns: (1e9 / summary.batches_per_sec.max(1e-9)) as u128,
                note: format!(
                    "{:.1} batches/s, {:.2} MB/s, mean PQ round {:.1} ms, {} anchors, {:.0} B L1/batch amortized",
                    summary.batches_per_sec,
                    summary.bytes_per_sec / 1e6,
                    (summary.mean_timings.seal_us + summary.mean_timings.open_us
                        + summary.mean_timings.attest_us) as f64
                        / 1000.0,
                    summary.anchors,
                    summary.amortized_l1_bytes_per_batch
                ),
            });
            println!();
            println!("{:=<100}", "=");
            println!("{:<58} {:>12} {:>10}   {}", "BENCHMARK", "TIME", "UNIT", "NOTES");
            println!("{:=<100}", "=");
            for r in &results {
                r.print();
            }
            println!("{:=<100}", "=");
            println!("host: {} cores", std::thread::available_parallelism().map(|c| c.get()).unwrap_or(1));
            return;
        }

        // committee-round thread ladder: seal → open → attest
        let sharded0 = ShardedBatch::encode(
            &SettlementBatch::new(payloads[0].clone()),
            RsConfig::new(16, 32),
        );
        for &t in &[1usize, 2, 4, 8, 16, 32] {
            let t0 = Instant::now();
            let dist = distribute_parallel(&sharded0, &committee, t).unwrap();
            let opened = open_all_parallel(&sharded0, &committee, &dist, t);
            let certs = collect_certificates_parallel(&sharded0, &committee, &opened, t);
            let dt = t0.elapsed().as_secs_f64();
            assert!(certs.verify_quorum(22).is_ok(), "quorum at t={}", t);
            results.push(Timed {
                name: format!("committee round 32 custodians, {} thread(s)", t),
                ns: (dt * 1e9) as u128,
                note: format!(
                    "32× ML-KEM seal + open + 32× ML-DSA attest + quorum [{:.0} B/µs]",
                    payload_len as f64 / 1e6 / dt.max(1e-9) * 1e6
                ),
            });
        }

        // full loop, sequential committee (threads=1) for the baseline
        let cfg_seq = SettlementLoopConfig {
            rs: RsConfig::new(16, 32),
            committee: 32,
            threshold: 22,
            anchor_cadence: 64,
            anchor_scheme: zoda_settlement::AnchorScheme::WotsC,
            threads: 1,
            sampling: None,
        };
        let (seq_summary, _) = run_settlement_loop(payloads.clone(), cfg_seq.clone());
        results.push(Timed {
            name: "settlement loop, sequential committee (128KiB/batch)".to_string(),
            ns: (1e9 / seq_summary.batches_per_sec.max(1e-9)) as u128,
            note: format!(
                "{:.1} batches/s, {:.2} MB/s, mean PQ round {:.1} ms/batch, worst {:.1} ms",
                seq_summary.batches_per_sec,
                seq_summary.bytes_per_sec / 1e6,
                (seq_summary.mean_timings.seal_us + seq_summary.mean_timings.open_us
                    + seq_summary.mean_timings.attest_us) as f64
                    / 1000.0,
                seq_summary.worst_posting_us as f64 / 1000.0
            ),
        });

        // full loop, parallel committee (auto threads)
        let cfg_par = SettlementLoopConfig {
            threads: 0,
            ..cfg_seq.clone()
        };
        let cfg_par = SettlementLoopConfig {
            threads: 0,
            ..cfg_seq.clone()
        };
        let (par_summary, _) = run_settlement_loop(payloads.clone(), cfg_par.clone());
        results.push(Timed {
            name: "settlement loop, parallel committee (128KiB/batch)".to_string(),
            ns: (1e9 / par_summary.batches_per_sec.max(1e-9)) as u128,
            note: format!(
                "{:.1} batches/s, {:.2} MB/s, mean PQ round {:.1} ms/batch, worst {:.1} ms, {} anchors, {:.0} B L1/batch amortized",
                par_summary.batches_per_sec,
                par_summary.bytes_per_sec / 1e6,
                (par_summary.mean_timings.seal_us + par_summary.mean_timings.open_us
                    + par_summary.mean_timings.attest_us) as f64
                    / 1000.0,
                par_summary.worst_posting_us as f64 / 1000.0,
                par_summary.anchors,
                par_summary.amortized_l1_bytes_per_batch
            ),
        });

        // loop with light-client tensor DAS sampling active
        let cfg_das = SettlementLoopConfig {
            anchor_scheme: zoda_settlement::AnchorScheme::WotsC,
            sampling: Some(TensorSamplingConfig {
                m: 32,
                k: 32,
                target_miss: 2f64.powi(-40),
                batch: 16,
                max_samples: 256,
            }),
            rs: cfg_seq.rs,
            committee: cfg_seq.committee,
            threshold: cfg_seq.threshold,
            anchor_cadence: cfg_seq.anchor_cadence,
            threads: 0,
        };
        let (das_summary, outcomes) = run_settlement_loop(payloads.clone(), cfg_das);
        let sampling_ok = outcomes
            .iter()
            .filter(|o| o.sampling.map(|s| s.available()).unwrap_or(false))
            .count();
        results.push(Timed {
            name: "settlement loop + tensor DAS sampling (128KiB/batch)".to_string(),
            ns: (1e9 / das_summary.batches_per_sec.max(1e-9)) as u128,
            note: format!(
                "{:.1} batches/s incl. sampling, {} sessions Available, mean sampling {:.1} ms/batch",
                das_summary.batches_per_sec,
                sampling_ok,
                das_summary.mean_timings.sampling_us as f64 / 1000.0
            ),
        });

        // amortization story: cadence 64 vs raw blob posting
        let mut loop_small = SettlementLoop::new(SettlementLoopConfig {
            rs: RsConfig::new(16, 32),
            committee: 32,
            threshold: 22,
            anchor_cadence: 64,
            anchor_scheme: zoda_settlement::AnchorScheme::WotsC,
            threads: 0,
            sampling: None,
        });
        for p in &payloads {
            let _ = loop_small.settle_payload(p.clone());
        }
        let amort = loop_small.amortized_l1_bytes_per_batch();
        results.push(Timed {
            name: "L1 footprint per 128KiB batch (root amortization)".to_string(),
            ns: 0,
            note: format!(
                "{:.0} B amortized vs 131,072 B raw blob — {:.0}× reduction",
                amort,
                131_072.0 / amort.max(1.0)
            ),
        });
    }

    // ---------------- BLAKE3 16-lane vertical engine ----------------
    if filter.is_empty() || filter == "blake3" {
        use zoda_math::blake3 as b3;
        println!("-- blake3 x16 engine -- kernel: {}", b3::kernel_name());

        // single-message hashing across the shapes the settlement path uses
        for len in [64usize, 8_768, 131_072] {
            let msg: Vec<u8> = (0..len).map(|i| (i % 251) as u8).collect();
            let gb = len as f64;
            results.push(bench(
                &format!("BLAKE3 hash {} B", len),
                "zoda-math scalar/vertical",
                match len { 64 => 20_000, 8_768 => 2_000, _ => 300 },
                move || b3::hash(&msg),
            ));
            let dt = results.last().unwrap().ns as f64;
            results.last_mut().unwrap().note = format!(
                "{} [{}] {:.2} GB/s",
                fmt_bytes(gb / dt * 1e9),
                len,
                gb / dt * 1e9
            );
        }

        // the 16-lane batch: shard-digest shape (36 B header + 8 KiB body × 16)
        let mut msgs: Vec<Vec<u8>> = (0..16)
            .map(|i| {
                let mut m = Vec::with_capacity(36 + 8_768);
                m.extend_from_slice(&[i as u8; 32]);
                m.extend_from_slice(&0u32.to_le_bytes());
                m.extend_from_slice(&[0x42u8; 8_768]);
                m
            })
            .collect();
        let refs: [&[u8]; 16] = std::array::from_fn(|i| msgs[i].as_slice());
        results.push(bench(
            "BLAKE3 hash_x16 (16 × 8.8 KiB, one vertical pass)",
            "settle encode hot path",
            50,
            || b3::hash_x16(refs),
        ));
        let dt = results.last().unwrap().ns as f64;
        results.last_mut().unwrap().note =
            format!("{} total, {:.2} GB/s effective", fmt_bytes(16.0 * 8_800.0 / dt * 1e9), 16.0 * 8_800.0 / dt * 1e9);

        // WOTS chain stepping: 16 lanes × 127 steps register-resident
        let mut lanes = b3::WotsLanesX16::default();
        let prefix = [1u32, 2, 3, 4, 5, 6];
        b3::derive_chain_keys_x16(&prefix, &mut lanes.key);
        for lane in 0..16 {
            for w in 0..4 {
                lanes.val[w][lane] = (lane as u32) * 100 + w as u32;
            }
            lanes.pos[lane] = lane as u32;
        }
        results.push(bench(
            "BLAKE3 step_wots_x16 (127 steps × 16 lanes)",
            "register-resident keyed chains",
            40,
            || {
                let mut l = lanes.clone();
                b3::step_wots_x16(&mut l, 127);
                l.pos[15]
            },
        ));
        let dt = results.last().unwrap().ns as f64;
        results.last_mut().unwrap().note = format!(
            "{:.2} M keyed compressions/s (16 lanes in lockstep)",
            16.0 * 127.0 / dt * 1e3
        );

        // sha256 contrast over the same 8.8 KiB body
        let body: Vec<u8> = (0..8_768).map(|i| (i % 251) as u8).collect();
        results.push(bench(
            "SHA-256 8.8 KiB (the pre-BLAKE3 encode path)",
            "zoda-math sha256",
            600,
            || zoda_math::sha256::sha256(&body),
        ));
    }

    // ---------------- networked custodian committee ----------------
    if filter.is_empty() || filter == "net" {
        use zoda_settlement::net::{CustodianService, NetCommittee};
        use zoda_settlement::parallel::{
            collect_certificates_parallel, distribute_parallel, open_all_parallel,
        };
        use zoda_settlement::{Custodian, SettlementBatch, ShardedBatch};
        use zoda_settlement::rs::RsConfig;

        println!("-- networked custodians (localhost TCP) --");
        let n = 16;
        let services: Vec<CustodianService> = (0..n)
            .map(|_| CustodianService::spawn(Custodian::generate(), "127.0.0.1:0").expect("bind"))
            .collect();
        let addrs: Vec<std::net::SocketAddr> = services.iter().map(|s| s.local_addr()).collect();
        let payload: Vec<u8> = (0..128 * 1024).map(|i| (i % 251) as u8).collect();
        let sharded = ShardedBatch::encode(&SettlementBatch::new(payload), RsConfig::new(16, 32));

        // in-process parallel round (same committee size) for contrast
        let custodians: Vec<Custodian> = (0..n).map(|_| Custodian::generate()).collect();
        let dist = distribute_parallel(&sharded, &custodians, 0).unwrap();
        let opened = open_all_parallel(&sharded, &custodians, &dist, 0);
        results.push(bench(
            "committee round in-process (16 custodians, 128 KiB)",
            "threads + shared memory",
            3,
            || {
                collect_certificates_parallel(&sharded, &custodians, &opened, 0).len()
            },
        ));

        let mut committee = NetCommittee::connect(&addrs).expect("connect");
        let round = |c: &mut NetCommittee| c.round(&sharded, 0).map(|s| s.len()).unwrap_or(0);
        results.push(bench(
            "committee round networked (16 custodians, 128 KiB)",
            "TCP fan-out, 1 conn/custodian",
            3,
            move || round(&mut committee),
        ));
    }

    // ---------------- WOTS+C hash-chain signatures (SLH-DSA successor evaluation) ----------------
    if filter.is_empty() || filter == "wots" {
        use zoda_stdpq::hashsign::AnchorSigner;
        use zoda_wots::{Account, AUTH_SIZE, SIG_SIZE, VerifyItem};

        let acct = Account::from_seed(0xC0FFEE);
        let msg = [0xAB_u8; 32];

        // key-state derivation K_0 (signer-side setup): 16 × 255 steps
        results.push(bench("WOTS+C K_0 derive (16×255 steps)", "keyed BLAKE3", 20, || {
            acct.key_hash(1)
        }));

        // sign at counter 0 (grinding + chain walk + next-key derive)
        let t0 = Instant::now();
        let auth = acct.sign_auth(0, &msg);
        results.push(Timed {
            name: "WOTS+C sign (grind+walk+K_{c+1})".to_string(),
            ns: t0.elapsed().as_nanos(),
            note: format!(
                "{} B signature, {} B steady-state auth",
                SIG_SIZE,
                AUTH_SIZE
            ),
        });

        // verify: 1,495 step hashes (the -27% verifier win)
        let item = VerifyItem {
            label: acct.label(),
            counter: 0,
            next_key_hash: auth.next_key_hash,
            expected_key_hash: acct.initial_key_hash(),
            msg: &msg,
            sig: &auth.sig,
        };
        results.push(bench("WOTS+C verify (1,495 steps)", "keyed BLAKE3", 100, || {
            zoda_wots::verify_one(&item)
        }));

        // SLH-DSA-128s for contrast (today's anchor signer)
        let anchor = AnchorSigner::generate();
        let root = [7u8; 32];
        results.push(bench("SLH-DSA-128s sign anchor", "FIPS 205", 3, || {
            anchor.sign("settlement-anchor/v1", &root)
        }));
        let apk = anchor.public_key();
        let asig = anchor.sign("settlement-anchor/v1", &root);
        results.push(bench("SLH-DSA-128s verify anchor", "FIPS 205", 10, || {
            zoda_stdpq::hashsign::verify(&apk, "settlement-anchor/v1", &root, &asig).is_ok()
        }));
        results.push(Timed {
            name: "auth size comparison".to_string(),
            ns: 0,
            note: "WOTS+C 288 B vs SLH-DSA-128s 7,856 B (27× smaller) vs ML-DSA-65 ~3,302 B".to_string(),
        });
    }

    println!();
    println!("{:=<100}", "=");
    println!("{:<58} {:>12} {:>10}   {}", "BENCHMARK", "TIME", "UNIT", "NOTES");
    println!("{:=<100}", "=");
    for r in &results {
        r.print();
    }
    println!("{:=<100}", "=");
    println!("host: {} cores", std::thread::available_parallelism().map(|c| c.get()).unwrap_or(1));
}
