use core::arch::x86_64::*;

use crate::simd::scalar;

pub fn log1p_inplace(xs: &mut [f32]) {
    unsafe { log1p_inplace_avx2(xs) }
}

#[target_feature(enable = "avx2")]
unsafe fn log1p_inplace_avx2(xs: &mut [f32]) {
    let mut i = 0usize;
    let len = xs.len();
    let ln2 = _mm256_set1_ps(core::f32::consts::LN_2);
    let one = _mm256_set1_ps(1.0);
    let two = _mm256_set1_ps(2.0);
    let c0 = _mm256_set1_ps(1.0);
    let c1 = _mm256_set1_ps(1.0 / 3.0);
    let c2 = _mm256_set1_ps(1.0 / 5.0);
    let c3 = _mm256_set1_ps(1.0 / 7.0);
    let c4 = _mm256_set1_ps(1.0 / 9.0);
    let exp_mask = _mm256_set1_epi32(0x7f800000u32 as i32);
    let mant_mask = _mm256_set1_epi32(0x007fffffu32 as i32);
    let one_bits = _mm256_set1_epi32(0x3f800000u32 as i32);
    let bias = _mm256_set1_epi32(127);

    while i + 8 <= len {
        let x = unsafe { _mm256_loadu_ps(xs.as_ptr().add(i)) };
        let y = _mm256_add_ps(x, one);
        let bits = _mm256_castps_si256(y);
        let exp = _mm256_srli_epi32(_mm256_and_si256(bits, exp_mask), 23);
        let exp = _mm256_sub_epi32(exp, bias);
        let mant = _mm256_or_si256(_mm256_and_si256(bits, mant_mask), one_bits);
        let m = _mm256_castsi256_ps(mant);

        let m_minus1 = _mm256_sub_ps(m, one);
        let m_plus1 = _mm256_add_ps(m, one);
        let y = _mm256_div_ps(m_minus1, m_plus1);
        let y2 = _mm256_mul_ps(y, y);

        let mut poly = _mm256_mul_ps(c4, y2);
        poly = _mm256_add_ps(poly, c3);
        poly = _mm256_mul_ps(poly, y2);
        poly = _mm256_add_ps(poly, c2);
        poly = _mm256_mul_ps(poly, y2);
        poly = _mm256_add_ps(poly, c1);
        poly = _mm256_mul_ps(poly, y2);
        poly = _mm256_add_ps(poly, c0);

        let logm = _mm256_mul_ps(two, _mm256_mul_ps(y, poly));
        let exp_f = _mm256_cvtepi32_ps(exp);
        let out = _mm256_add_ps(logm, _mm256_mul_ps(exp_f, ln2));
        unsafe { _mm256_storeu_ps(xs.as_mut_ptr().add(i), out) };
        i += 8;
    }

    if i < len {
        scalar::log1p_inplace(&mut xs[i..]);
    }
}
