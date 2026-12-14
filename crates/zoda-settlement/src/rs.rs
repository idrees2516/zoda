//! Systematic Reed-Solomon erasure code over `GF(2^31-1)` with a Cauchy
//! extension matrix.
//!
//! The generator matrix is `[ I_k ; C ]` where `C` is an `(n-k) × k`
//! **Cauchy** matrix `c[j][i] = 1 / (x_j - y_i)` with pairwise-distinct
//! `x` (for parity rows) and `y` (for data columns), disjoint sets. The
//! Cauchy structure guarantees every square submatrix is invertible, hence
//! the code is MDS: **any `k` of the `n` shards reconstruct the data** —
//! no erasure pattern of `n-k` losses can defeat it. (This is why Cauchy is
//! used in production erasure systems rather than naive Vandermonde
//! extensions, which are not MDS for all patterns.)
//!
//! Encode: parity shard `j = Σ_i c[j][i] · data_i`, inner products run
//! through the AVX-512 16-lane multiply-accumulate kernel
//! ([`crate::avx512::madd_vec`]).
//!
//! Decode: Gaussian elimination over `GF(p)` on the `k×k` matrix formed by
//! the `k` surviving shard rows, then the same 16-lane row combination.

use crate::avx512::{madd_vec, mul_vec};
use crate::field::{self, inv, mul};

/// Reed-Solomon parameters. Any `k` of `n` shards reconstruct.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RsConfig {
    pub k: usize,
    pub n: usize,
}

impl RsConfig {
    /// Sanity-checked constructor: `1 ≤ k ≤ n ≤ 2^31 - 1`, and n ≤ 65535
    /// keeps shard-index headers compact in practice.
    pub fn new(k: usize, n: usize) -> RsConfig {
        assert!(k >= 1 && k <= n, "need 1 <= k <= n");
        assert!(n < 65536, "n < 65536 keeps shard headers compact");
        RsConfig { k, n }
    }

    /// Number of parity shards.
    pub fn parity(&self) -> usize {
        self.n - self.k
    }

    /// The Cauchy coefficient for parity row `j` (0-based within the parity
    /// block) and data column `i`. x_j = k + j, y_i = i — disjoint ranges,
    /// x_j ≠ y_i for all pairs, so the denominator never vanishes.
    fn cauchy(j: usize, i: usize, k: usize) -> u32 {
        let x = (k + j) as u32;
        let y = i as u32;
        let d = field::sub(x, y); // x - y mod P, never 0
        debug_assert!(d != 0);
        inv(d)
    }
}

/// Encode `data` (k shards, each `len` field elements, all values `< P`)
/// into `n` shards (k systematic + n-k parity), each `len` elements.
///
/// Returns `n` shard bodies in index order — shard `i < k` is a copy of
/// `data[i]`. Parity rows are computed in parallel across available cores
/// (each row writes a disjoint output, no synchronization needed).
pub fn encode(config: &RsConfig, data: &[Vec<u32>]) -> Vec<Vec<u32>> {
    let k = config.k;
    let n = config.n;
    assert_eq!(data.len(), k, "k data shards required");
    let len = data.first().map(|s| s.len()).unwrap_or(0);
    assert!(data.iter().all(|s| s.len() == len));

    let mut shards: Vec<Vec<u32>> = Vec::with_capacity(n);
    for i in 0..k {
        shards.push(data[i].clone());
    }
    for _ in k..n {
        shards.push(vec![0u32; len]);
    }

    let parity = config.parity();
    let cpus = std::thread::available_parallelism()
        .map(|c| c.get())
        .unwrap_or(1)
        .max(1);
    // parallelize when there is enough per-row work to amortize spawn cost
    let use_threads = parity >= 2 && len >= 1024 && cpus >= 2;

    if use_threads {
        std::thread::scope(|scope| {
            let (data_rows, parity_rows) = shards.split_at_mut(k);
            let data_ref = &data_rows[..k.min(data_rows.len())];
            let rows_per = (parity + cpus - 1) / cpus;
            let mut handles = Vec::new();
            for (chunk_no, rows) in parity_rows.chunks_mut(rows_per).enumerate() {
                let j0 = chunk_no * rows_per;
                handles.push(scope.spawn(move || {
                    for (jj, out) in rows.iter_mut().enumerate() {
                        let j = j0 + jj; // index within the parity block
                        for i in 0..k {
                            let c = RsConfig::cauchy(j, i, k);
                            if i == 0 {
                                mul_vec(&data_ref[0], out, c);
                            } else {
                                madd_vec(&data_ref[i], out, c);
                            }
                        }
                    }
                }));
            }
            for h in handles {
                h.join().expect("parity row thread panicked");
            }
        });
    } else {
        // parity rows: out_j = Σ_i cauchy(j, i) * data_i
        for j in 0..parity {
            let out = &mut shards[k + j];
            for i in 0..k {
                let c = RsConfig::cauchy(j, i, k);
                if i == 0 {
                    mul_vec(&data[0], out, c);
                } else {
                    madd_vec(&data[i], out, c);
                }
            }
        }
    }
    shards
}

/// Invert a `k×k` matrix over `GF(p)` by Gaussian elimination.
/// Returns `None` if singular (cannot happen for valid Cauchy submatrices).
fn invert(matrix: &[Vec<u32>], k: usize) -> Option<Vec<Vec<u32>>> {

    // augmented [M | I]
    let mut a: Vec<Vec<u32>> = matrix
        .iter()
        .enumerate()
        .map(|(r, row)| {
            let mut ext = row.clone();
            for c in 0..k {
                ext.push(if c == r { 1 } else { 0 });
            }
            ext
        })
        .collect();

    for col in 0..k {
        // pivot search
        let mut piv = None;
        for r in col..k {
            if a[r][col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = piv?; // singular
        a.swap(col, piv);
        let pv = a[col][col];
        let piv_inv = inv(pv);
        for x in a[col].iter_mut() {
            *x = mul(*x, piv_inv);
        }
        // eliminate other rows
        for r in 0..k {
            if r != col && a[r][col] != 0 {
                let f = a[r][col];
                for c in 0..2 * k {
                    let sub = mul(f, a[col][c]);
                    a[r][c] = field::sub(a[r][c], sub);
                }
            }
        }
    }
    // extract right half
    Some(a.into_iter().map(|row| row[k..].to_vec()).collect())
}

/// Recover the original `k` data shards from any `k` surviving shards.
///
/// `indices` are the shard indices (each `< n`), `shards` their bodies.
/// Returns the k original data shards.
pub fn decode(
    config: &RsConfig,
    indices: &[usize],
    shards: &[Vec<u32>],
) -> Option<Vec<Vec<u32>>> {
    let k = config.k;
    assert_eq!(indices.len(), k, "exactly k shards required");
    assert_eq!(shards.len(), k);
    let len = shards[0].len();
    assert!(shards.iter().all(|s| s.len() == len));

    // Build the k×k submatrix: row for shard idx is identity row (idx) if
    // idx < k, else the Cauchy row (idx - k).
    let mut m = Vec::with_capacity(k);
    for &idx in indices {
        assert!(idx < config.n, "shard index out of range");
        let mut row = vec![0u32; k];
        if idx < k {
            row[idx] = 1;
        } else {
            for i in 0..k {
                row[i] = RsConfig::cauchy(idx - k, i, k);
            }
        }
        m.push(row);
    }
    let minv = invert(&m, k)?;

    // data_i = Σ_r minv[i][r] * shard_r  (row combination, vectorized)
    let mut data: Vec<Vec<u32>> = (0..k).map(|_| vec![0u32; len]).collect();
    for i in 0..k {
        let mut first = true;
        for r in 0..k {
            let c = minv[i][r];
            if c != 0 {
                if first {
                    mul_vec(&shards[r], &mut data[i], c);
                    first = false;
                } else {
                    madd_vec(&shards[r], &mut data[i], c);
                }
            }
        }
    }
    Some(data)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field;

    fn rand_shard(seed: u64, len: usize) -> Vec<u32> {
        let mut x = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push((x % field::P as u64) as u32);
        }
        out
    }

    #[test]
    fn encode_produces_n_shards_of_equal_length() {
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(100 + i, 64)).collect();
        let shards = encode(&cfg, &data);
        assert_eq!(shards.len(), 8);
        assert!(shards.iter().all(|s| s.len() == 64));
        assert_eq!(&shards[..4], &data[..]);
    }

    #[test]
    fn systematic_prefix_is_data() {
        let cfg = RsConfig::new(8, 16);
        let data: Vec<_> = (0..8).map(|i| rand_shard(7 + i, 33)).collect();
        let shards = encode(&cfg, &data);
        for i in 0..8 {
            assert_eq!(shards[i], data[i]);
        }
    }

    #[test]
    fn recover_from_exact_k_systematic() {
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(900 + i, 48)).collect();
        let shards = encode(&cfg, &data);
        let rec = decode(&cfg, &[0, 1, 2, 3], &shards[..4]).unwrap();
        assert_eq!(rec, data);
    }

    #[test]
    fn recover_from_all_parity() {
        // lose ALL data shards, keep k parity shards
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(500 + i, 48)).collect();
        let shards = encode(&cfg, &data);
        let rec = decode(&cfg, &[4, 5, 6, 7], &shards[4..]).unwrap();
        assert_eq!(rec, data);
    }

    #[test]
    fn recover_from_mixed_pattern() {
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(300 + i, 48)).collect();
        let shards = encode(&cfg, &data);
        // pattern: data 0,2 + parity 4,6
        let idx = [0, 2, 4, 6];
        let picked: Vec<Vec<u32>> = idx.iter().map(|&i| shards[i].clone()).collect();
        let rec = decode(&cfg, &idx, &picked).unwrap();
        assert_eq!(rec, data);
    }

    #[test]
    fn all_erasure_patterns_k4_n8() {
        // exhaustive over every k-subset of shards
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(700 + i, 16)).collect();
        let shards = encode(&cfg, &data);
        let n = 8usize;
        for mask in 1u16..=(1u16 << n) - 1 {
            let idx: Vec<usize> = (0..n).filter(|b| mask & (1 << b) != 0).collect();
            if idx.len() != 4 {
                continue;
            }
            let picked: Vec<Vec<u32>> = idx.iter().map(|&i| shards[i].clone()).collect();
            let rec = decode(&cfg, &idx, &picked).unwrap_or_else(|| {
                panic!("singular for pattern {:?}", idx);
            });
            assert_eq!(rec, data, "pattern {:?}", idx);
        }
    }

    #[test]
    fn larger_config_recovery() {
        for &(k, n) in &[(16usize, 32usize), (32, 64), (8, 72)] {
            let cfg = RsConfig::new(k, n);
            let data: Vec<_> = (0..k).map(|i| rand_shard(31 * k as u64 + i as u64 + 1, 1040)).collect();
            let shards = encode(&cfg, &data);
            // drop the first n-k shards entirely: keep the last k
            let idx: Vec<usize> = (n - k..n).collect();
            let picked: Vec<Vec<u32>> = idx.iter().map(|&i| shards[i].clone()).collect();
            let rec = decode(&cfg, &idx, &picked).unwrap();
            assert_eq!(rec, data, "k={} n={}", k, n);
        }
    }

    #[test]
    fn zero_length_shards() {
        let cfg = RsConfig::new(2, 4);
        let data = vec![vec![], vec![]];
        let shards = encode(&cfg, &data);
        assert_eq!(shards.len(), 4);
        let rec = decode(&cfg, &[1, 3], &[shards[1].clone(), shards[3].clone()]).unwrap();
        assert_eq!(rec.len(), 2);
    }

    #[test]
    fn simd_and_scalar_paths_agree() {
        // encode is SIMD-dispatched internally; verify against a pure
        // scalar re-implementation of the parity row
        let cfg = RsConfig::new(4, 8);
        let data: Vec<_> = (0..4).map(|i| rand_shard(0xBEEF + i, 32)).collect();
        let shards = encode(&cfg, &data);
        for j in 0..cfg.parity() {
            let mut out = vec![0u32; 32];
            for i in 0..4 {
                let c = RsConfig::cauchy(j, i, 4);
                for e in 0..32 {
                    out[e] = field::add(out[e], field::mul(c, data[i][e]));
                }
            }
            assert_eq!(shards[4 + j], out, "parity row {}", j);
        }
    }
}

