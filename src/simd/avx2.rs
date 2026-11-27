//! AVX2 + FMA `log1p`. 8-wide; tail (`len % 8`) defers to scalar.

use core::arch::x86_64::*;

use crate::simd::scalar;

pub(super) fn log1p_inplace(xs: &mut [f32]) {
    // SAFETY: dispatcher only routes here when avx2+fma are detected.
    unsafe { log1p_inplace_avx2_fma(xs) }
}

#[target_feature(enable = "avx2,fma")]
unsafe fn log1p_inplace_avx2_fma(xs: &mut [f32]) {
    let ln2 = _mm256_set1_ps(core::f32::consts::LN_2);
    let half = _mm256_set1_ps(0.5);
    let one = _mm256_set1_ps(1.0);
    let two = _mm256_set1_ps(2.0);

    let c1 = _mm256_set1_ps(1.0);
    let c3 = _mm256_set1_ps(1.0 / 3.0);
    let c5 = _mm256_set1_ps(1.0 / 5.0);
    let c7 = _mm256_set1_ps(1.0 / 7.0);
    let c9 = _mm256_set1_ps(1.0 / 9.0);
    let c11 = _mm256_set1_ps(1.0 / 11.0);

    let exp_mask = _mm256_set1_epi32(0x7f80_0000u32 as i32);
    let mant_mask = _mm256_set1_epi32(0x007f_ffffu32 as i32);
    let one_bits = _mm256_set1_epi32(0x3f80_0000u32 as i32);
    let bias = _mm256_set1_epi32(127);
    let sqrt2_bits = _mm256_set1_epi32(0x3fb5_04f3u32 as i32);

    let len = xs.len();
    let chunks = len / 8;

    for chunk in 0..chunks {
        let off = chunk * 8;
        // SAFETY: `off + 8 <= len` by construction of `chunks`.
        let x = unsafe { _mm256_loadu_ps(xs.as_ptr().add(off)) };
        let y = _mm256_add_ps(one, x);
        let bits = _mm256_castps_si256(y);

        let exp_raw = _mm256_srli_epi32(_mm256_and_si256(bits, exp_mask), 23);
        let exp_i = _mm256_sub_epi32(exp_raw, bias);

        let m_bits = _mm256_or_si256(_mm256_and_si256(bits, mant_mask), one_bits);
        let mut m = _mm256_castsi256_ps(m_bits);
        let mut e = _mm256_cvtepi32_ps(exp_i);

        // m > sqrt(2): halve m, bump e.
        let cmp = _mm256_cmpgt_epi32(m_bits, sqrt2_bits);
        let cmp_f = _mm256_castsi256_ps(cmp);
        let m_half = _mm256_mul_ps(m, half);
        m = _mm256_blendv_ps(m, m_half, cmp_f);
        e = _mm256_add_ps(e, _mm256_and_ps(cmp_f, one));

        let z = _mm256_div_ps(_mm256_sub_ps(m, one), _mm256_add_ps(m, one));
        let z2 = _mm256_mul_ps(z, z);

        let mut p = c11;
        p = _mm256_fmadd_ps(p, z2, c9);
        p = _mm256_fmadd_ps(p, z2, c7);
        p = _mm256_fmadd_ps(p, z2, c5);
        p = _mm256_fmadd_ps(p, z2, c3);
        p = _mm256_fmadd_ps(p, z2, c1);

        let log_m = _mm256_mul_ps(two, _mm256_mul_ps(z, p));
        let error = _mm256_sub_ps(x, _mm256_sub_ps(y, one));
        let out = _mm256_add_ps(_mm256_fmadd_ps(e, ln2, log_m), _mm256_div_ps(error, y));

        // SAFETY: same bound as the load.
        unsafe { _mm256_storeu_ps(xs.as_mut_ptr().add(off), out) };
    }

    let tail_start = chunks * 8;
    if tail_start < len {
        scalar::log1p_inplace(&mut xs[tail_start..]);
    }
}
