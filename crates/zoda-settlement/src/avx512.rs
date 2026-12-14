//! AVX-512 16-lane field kernels over `GF(2^31-1)`.
//!
//! One `AVX512F` register holds **16 field elements** (32-bit lanes). The
//! multiply uses `vpmuludq` (`_mm512_mul_epu32`), the only full-product
//! instruction: it computes 64-bit products of the *low* 32-bit halves of
//! each 64-bit lane. Handling the natural `[e0, o0, e1, o1, …]` element
//! order as (even, odd) pairs per 64-bit lane gives all 16 products with
//! two multiply passes, and the Mersenne reduction is branch-free:
//!
//! ```text
//! prod = a·b = hi31·2^31 + lo31        (exact 62-bit product)
//! 2^31 ≡ 1 (mod P)  ⟹  prod ≡ hi31 + lo31 (mod P), sum < 2^32
//! ```
//!
//! Reduction runs in the 64-bit lanes (`srli_epi64`/`and`/`add_epi64`
//! plus two masked conditional subtractions), so the high 32 bits of each
//! lane end up zero — even and odd results are then re-assembled with a
//! single `OR`. Every instruction used is baseline **AVX-512F**:
//! `mul_epu32`, `mullo_epi32` (unused here), `srli_epi64`, `slli_epi64`,
//! `and_si512`, `or_si512`, `add_epi64`, `cmpgt_epu64_mask`,
//! `mask_sub_epi64`, `set1_epi64`, `set1_epi32`, loadu/storeu.
//!
//! Dispatch is runtime: the public functions detect `avx512f` once and
//! route to the intrinsics kernels; otherwise portable scalar code runs.
//! Both paths are cross-checked property-style in the tests.

#[cfg(target_arch = "x86_64")]
pub mod x86 {
    use core::arch::x86_64::*;

    /// Multiply 16 consecutive field elements by `coef`, writing
    /// `out[i] = coef * src[i] mod P`.
    ///
    /// # Safety
    /// AVX-512F must be available (caller checks); `src`/`out` must be
    /// valid for 16 u32 reads/writes and must not alias.
    #[target_feature(enable = "avx512f")]
    pub unsafe fn mul_vec_16(src: *const u32, out: *mut u32, coef: u32) {
        let c = _mm512_set1_epi32(coef as i32);
        // constants in the 64-bit-lane domain
        let m31 = _mm512_set1_epi64(0x7FFF_FFFF);
        let p64 = _mm512_set1_epi64(crate::field::P as i64);
        let pm1_64 = _mm512_set1_epi64((crate::field::P - 1) as i64);

        let x = _mm512_loadu_si512(src as *const __m512i);
        // even products: low u32 of each 64-bit lane
        let p_even = _mm512_mul_epu32(x, c);
        // odd products: shift odds into the low halves
        let x_odd = _mm512_srli_epi64(x, 32);
        let p_odd = _mm512_mul_epu32(x_odd, c);

        // reduce each 64-bit product: t = (P>>31) + (P & 0x7FFFFFFF)
        let r_even = reduce64(p_even, m31, p64, pm1_64);
        let r_odd = reduce64(p_odd, m31, p64, pm1_64);

        // assemble: evens in low halves, odds shifted to high halves
        let res = _mm512_or_si512(r_even, _mm512_slli_epi64(r_odd, 32));
        _mm512_storeu_si512(out as *mut __m512i, res);
    }

    /// Accumulate: `acc[i] += coef * src[i] mod P`.
    ///
    /// # Safety
    /// Same requirements as [`mul_vec_16`].
    #[target_feature(enable = "avx512f")]
    pub unsafe fn madd_vec_16(src: *const u32, acc: *mut u32, coef: u32) {
        let c = _mm512_set1_epi32(coef as i32);
        let m31 = _mm512_set1_epi64(0x7FFF_FFFF);
        let p64 = _mm512_set1_epi64(crate::field::P as i64);
        let pm1_64 = _mm512_set1_epi64((crate::field::P - 1) as i64);
        let m_lo32 = _mm512_set1_epi64(0xFFFF_FFFF);
        let p_hi = _mm512_set1_epi64(((crate::field::P as u64) << 32) as i64);
        let pm1_hi = _mm512_set1_epi64((((crate::field::P - 1) as u64) << 32) as i64);

        let x = _mm512_loadu_si512(src as *const __m512i);
        let a = _mm512_loadu_si512(acc as *const __m512i);

        let p_even = _mm512_mul_epu32(x, c);
        let x_odd = _mm512_srli_epi64(x, 32);
        let p_odd = _mm512_mul_epu32(x_odd, c);
        let r_even = reduce64(p_even, m31, p64, pm1_64);
        let r_odd = reduce64(p_odd, m31, p64, pm1_64);

        // even halves: acc & 0xFFFFFFFF + r_even (per 64-bit lane)
        let a_lo = _mm512_and_si512(a, m_lo32);
        let s_lo = _mm512_add_epi64(a_lo, r_even);
        let m1 = _mm512_cmpgt_epu64_mask(s_lo, pm1_64);
        let s_lo = _mm512_mask_sub_epi64(s_lo, m1, s_lo, p64);
        // odd halves: (acc >> 32) + r_odd, kept in the high 32 bits
        let a_hi = _mm512_slli_epi64(_mm512_srli_epi64(a, 32), 32);
        let s_hi = _mm512_add_epi64(a_hi, _mm512_slli_epi64(r_odd, 32));
        let m2 = _mm512_cmpgt_epu64_mask(s_hi, pm1_hi);
        let s_hi = _mm512_mask_sub_epi64(s_hi, m2, s_hi, p_hi);

        let res = _mm512_or_si512(s_lo, s_hi);
        _mm512_storeu_si512(acc as *mut __m512i, res);
    }

    /// Reduce the 8 products in the 64-bit lanes of `p` modulo `P`.
    /// The high 32 bits of each lane are zero afterwards.
    #[inline(always)]
    unsafe fn reduce64(p: __m512i, m31: __m512i, p64: __m512i, pm1_64: __m512i) -> __m512i {
        let hi31 = _mm512_srli_epi64(p, 31);
        let lo31 = _mm512_and_si512(p, m31);
        let t = _mm512_add_epi64(hi31, lo31); // < 2^32, high 32 bits zero
        let m1 = _mm512_cmpgt_epu64_mask(t, pm1_64);
        let r1 = _mm512_mask_sub_epi64(t, m1, t, p64);
        let m2 = _mm512_cmpgt_epu64_mask(r1, pm1_64);
        _mm512_mask_sub_epi64(r1, m2, r1, p64)
    }
}

/// Runtime detection (cached by the std macro).
#[cfg(target_arch = "x86_64")]
fn has_avx512f() -> bool {
    // SAFETY: pure CPUID feature query, no state.
    std::arch::is_x86_feature_detected!("avx512f")
}

/// `out[i] = coef * src[i] mod P` over arbitrary-length slices.
/// Falls back to scalar code when AVX-512F is absent.
pub fn mul_vec(src: &[u32], out: &mut [u32], coef: u32) {
    assert_eq!(src.len(), out.len());
    #[cfg(target_arch = "x86_64")]
    {
        if has_avx512f() {
            let n = src.len() / 16 * 16;
            for (s, o) in src[..n]
                .chunks_exact(16)
                .zip(out[..n].chunks_exact_mut(16))
            {
                // SAFETY: slices are valid, non-aliasing, ≥16 elements.
                unsafe {
                    x86::mul_vec_16(s.as_ptr(), o.as_mut_ptr(), coef);
                }
            }
            for i in n..src.len() {
                out[i] = crate::field::mul(coef, src[i]);
            }
            return;
        }
    }
    for i in 0..src.len() {
        out[i] = crate::field::mul(coef, src[i]);
    }
}

/// `acc[i] += coef * src[i] mod P` over arbitrary-length slices.
pub fn madd_vec(src: &[u32], acc: &mut [u32], coef: u32) {
    assert_eq!(src.len(), acc.len());
    #[cfg(target_arch = "x86_64")]
    {
        if has_avx512f() {
            let n = src.len() / 16 * 16;
            for (s, a) in src[..n]
                .chunks_exact(16)
                .zip(acc[..n].chunks_exact_mut(16))
            {
                // SAFETY: slices are valid, non-aliasing, ≥16 elements.
                unsafe {
                    x86::madd_vec_16(s.as_ptr(), a.as_mut_ptr(), coef);
                }
            }
            for i in n..src.len() {
                acc[i] = crate::field::madd(acc[i], coef, src[i]);
            }
            return;
        }
    }
    for i in 0..src.len() {
        acc[i] = crate::field::madd(acc[i], coef, src[i]);
    }
}

/// Which kernel path the dispatch chose — for the benchmark harness.
pub fn kernel_name() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if has_avx512f() {
            return "avx512f-16lane";
        }
    }
    "scalar"
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field;

    fn xorshift(seed: u64) -> impl FnMut() -> u32 {
        let mut x = seed;
        move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % field::P as u64) as u32
        }
    }

    #[test]
    fn mul_vec_matches_scalar() {
        let mut rng = xorshift(0xDEADBEEF);
        for len in [16, 32, 33, 64, 100, 16 * 7 + 3] {
            let src: Vec<u32> = (0..len).map(|_| rng()).collect();
            let coef = rng();
            let mut simd = vec![0u32; len];
            mul_vec(&src, &mut simd, coef);
            let scalar: Vec<u32> = src.iter().map(|&v| field::mul(coef, v)).collect();
            assert_eq!(simd, scalar, "len={}", len);
        }
    }

    #[test]
    fn madd_vec_matches_scalar() {
        let mut rng = xorshift(0xC0FFEE42);
        for len in [16, 32, 33, 64, 100] {
            let src: Vec<u32> = (0..len).map(|_| rng()).collect();
            let mut acc: Vec<u32> = (0..len).map(|_| rng()).collect();
            let coef = rng();
            let mut acc_scalar = acc.clone();
            madd_vec(&src, &mut acc, coef);
            for i in 0..len {
                acc_scalar[i] = field::madd(acc_scalar[i], coef, src[i]);
            }
            assert_eq!(acc, acc_scalar, "len={}", len);
        }
    }

    #[test]
    fn repeated_madd_stays_in_field() {
        // stress the conditional-subtract path with many accumulations
        let mut rng = xorshift(0x5EED_5EED);
        let len = 64;
        let src: Vec<u32> = (0..len).map(|_| rng()).collect();
        let mut acc = vec![0u32; len];
        let mut acc_scalar = vec![0u32; len];
        for _ in 0..1000 {
            let coef = rng();
            madd_vec(&src, &mut acc, coef);
            for i in 0..len {
                acc_scalar[i] = field::madd(acc_scalar[i], coef, src[i]);
            }
        }
        assert_eq!(acc, acc_scalar);
        assert!(acc.iter().all(|&v| v < field::P));
    }

    #[test]
    fn full_field_sweep_edges() {
        // extremes: P-1, P-2, 1, around 2^30, zero
        let src = vec![
            field::P - 1,
            field::P - 2,
            1,
            2,
            (1 << 30) - 1,
            1 << 30,
            (1 << 30) + 1,
            field::P - 3,
            0,
            3,
            5,
            7,
            0x4000_0000 - 3,
            0x4000_0000 - 2,
            0x4000_0000 - 1,
            0x4000_0000,
        ];
        for coef in [field::P - 1, field::P - 2, 1, 1 << 30, (1 << 30) + 12345] {
            let mut simd = vec![0u32; src.len()];
            mul_vec(&src, &mut simd, coef);
            let scalar: Vec<u32> = src.iter().map(|&v| field::mul(coef, v)).collect();
            assert_eq!(simd, scalar, "coef={}", coef);
        }
    }

    #[test]
    fn kernel_reported() {
        let k = kernel_name();
        assert!(k == "avx512f-16lane" || k == "scalar");
    }
}
