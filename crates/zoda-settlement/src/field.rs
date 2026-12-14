//! The Mersenne-31 prime field `GF(p)` with `p = 2^31 - 1`.
//!
//! Chosen for AVX-512: 32-bit lanes hold a full field element, and
//! reduction after a 62-bit product uses only shifts, masks, adds and
//! conditional subtractions — every op is a 512-bit `AVX512F` instruction
//! covering **16 field elements at once** (see [`crate::avx512`]).
//!
//! Invariants: every element stored in a `u32` is `< p`.

/// The Mersenne-31 prime modulus.
pub const P: u32 = 2_u32.pow(31) - 1;

/// Modular add. Both inputs must be `< P`.
#[inline(always)]
pub fn add(a: u32, b: u32) -> u32 {
    let t = a + b; // a + b < 2P < 2^32, no overflow
    if t >= P {
        t - P
    } else {
        t
    }
}

/// Modular subtract. Both inputs must be `< P`.
#[inline(always)]
pub fn sub(a: u32, b: u32) -> u32 {
    // a + P - b: a < P, so a + P < 2^32; result < 2P
    let t = a + P - b;
    if t >= P {
        t - P
    } else {
        t
    }
}

/// Modular multiply via the Mersenne identity `2^31 ≡ 1 (mod P)`.
///
/// `a*b = hi31 * 2^31 + lo31` exactly, hence `a*b ≡ hi31 + lo31 (mod P)`;
/// `hi31 + lo31 < 2^32` fits a `u32`, and two conditional subtractions
/// finish the reduction. Scalar reference for the AVX-512 kernel.
#[inline(always)]
pub fn mul(a: u32, b: u32) -> u32 {
    // full 64-bit product, split into 31+31 bits
    let prod = (a as u64) * (b as u64);
    let lo31 = (prod & 0x7FFF_FFFF) as u32;
    let hi31 = (prod >> 31) as u32;
    let t = hi31 + lo31; // < 2^32
    let r = if t >= P { t - P } else { t };
    if r >= P {
        r - P
    } else {
        r
    }
}

/// `mul` followed by `add` (fused multiply-add, scalar reference).
#[inline(always)]
pub fn madd(acc: u32, a: u32, b: u32) -> u32 {
    add(acc, mul(a, b))
}

/// Exponentiation by squaring. Base and exponent in `u32`; result `< P`.
pub fn pow(base: u32, mut exp: u32) -> u32 {
    let mut acc: u32 = 1;
    let mut b = base % P;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul(acc, b);
        }
        b = mul(b, b);
        exp >>= 1;
    }
    acc
}

/// Multiplicative inverse via Fermat (P is prime). `a` must be non-zero.
pub fn inv(a: u32) -> u32 {
    debug_assert!(a != 0 && a < P);
    pow(a, P - 2)
}

/// Inversion of a batch of values (one `pow`-based inverse plus
/// multiplications — O(n) inversions at the cost of ~3n multiplies).
pub fn batch_inv(values: &[u32]) -> Vec<u32> {
    let mut prefix = Vec::with_capacity(values.len());
    let mut acc: u32 = 1;
    for &v in values {
        if v == 0 {
            break;
        }
        prefix.push(acc);
        acc = mul(acc, v);
    }
    let mut acc_inv = inv(acc);
    let mut out = vec![0u32; values.len()];
    for i in (0..prefix.len()).rev() {
        out[i] = mul(acc_inv, prefix[i]);
        acc_inv = mul(acc_inv, values[i]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_mul(a: u32, b: u32) -> u64 {
        (a as u64) * (b as u64) % P as u64
    }

    #[test]
    fn basics() {
        assert_eq!(add(P - 1, 1), 0);
        assert_eq!(add(P - 1, 2), 1);
        assert_eq!(sub(0, 1), P - 1);
        assert_eq!(sub(5, 3), 2);
        assert_eq!(mul(0, 12345), 0);
        assert_eq!(mul(1, 12345), 12345);
        assert_eq!(mul(2, P - 1), P - 2); // 2*(-1) = -2 = P-2
    }

    #[test]
    fn mul_matches_naive_on_random_values() {
        let mut x: u64 = 0x9E3779B97F4A7C15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..100_000 {
            let a = (next() % P as u64) as u32;
            let b = (next() % P as u64) as u32;
            assert_eq!(mul(a, b) as u64, naive_mul(a, b), "a={} b={}", a, b);
        }
    }

    #[test]
    fn inverse_roundtrip() {
        for a in [1u32, 2, 3, 7, 12345, P - 1, P - 2, 0x5555_5555] {
            assert_eq!(1, mul(inv(a), a));
            assert_eq!(1, mul(a, inv(a)));
        }
    }

    #[test]
    fn batch_inverse_matches() {
        let vals = vec![3u32, 5, 7, 11, 13, P - 1, 17];
        let bi = batch_inv(&vals);
        for (i, &v) in vals.iter().enumerate() {
            assert_eq!(mul(bi[i], v), 1);
        }
    }

    #[test]
    fn madd_composition() {
        let (a, b, acc) = (12345u32, 6789u32, 999u32);
        assert_eq!(madd(acc, a, b), add(acc, mul(a, b)));
    }

    #[test]
    fn pow_properties() {
        assert_eq!(pow(2, 0), 1);
        assert_eq!(pow(2, 31), 1); // Fermat for Mersenne-31
        assert_eq!(pow(5, P - 1), 1);
    }
}
