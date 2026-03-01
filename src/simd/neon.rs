use core::arch::aarch64::*;

use crate::simd::scalar;

pub fn log1p_inplace(xs: &mut [f32]) {
    unsafe { log1p_inplace_neon(xs) }
}

#[target_feature(enable = "neon")]
unsafe fn log1p_inplace_neon(xs: &mut [f32]) {
    let mut i = 0usize;
    let len = xs.len();
    let ln2 = vdupq_n_f32(core::f32::consts::LN_2);
    let one = vdupq_n_f32(1.0);
    let two = vdupq_n_f32(2.0);
    let c0 = vdupq_n_f32(1.0);
    let c1 = vdupq_n_f32(1.0 / 3.0);
    let c2 = vdupq_n_f32(1.0 / 5.0);
    let c3 = vdupq_n_f32(1.0 / 7.0);
    let c4 = vdupq_n_f32(1.0 / 9.0);
    let exp_mask = vdupq_n_u32(0x7f800000u32);
    let mant_mask = vdupq_n_u32(0x007fffffu32);
    let one_bits = vdupq_n_u32(0x3f800000u32);
    let bias = vdupq_n_s32(127);

    while i + 4 <= len {
        let x = unsafe { vld1q_f32(xs.as_ptr().add(i)) };
        let y = vaddq_f32(x, one);
        let bits = vreinterpretq_u32_f32(y);
        let exp = vshrq_n_u32(vandq_u32(bits, exp_mask), 23);
        let exp = vsubq_s32(vreinterpretq_s32_u32(exp), bias);
        let mant = vorrq_u32(vandq_u32(bits, mant_mask), one_bits);
        let m = vreinterpretq_f32_u32(mant);

        let m_minus1 = vsubq_f32(m, one);
        let m_plus1 = vaddq_f32(m, one);
        let y = vdivq_f32(m_minus1, m_plus1);
        let y2 = vmulq_f32(y, y);

        let mut poly = vmulq_f32(c4, y2);
        poly = vaddq_f32(poly, c3);
        poly = vmulq_f32(poly, y2);
        poly = vaddq_f32(poly, c2);
        poly = vmulq_f32(poly, y2);
        poly = vaddq_f32(poly, c1);
        poly = vmulq_f32(poly, y2);
        poly = vaddq_f32(poly, c0);

        let logm = vmulq_f32(two, vmulq_f32(y, poly));
        let exp_f = vcvtq_f32_s32(exp);
        let out = vaddq_f32(logm, vmulq_f32(exp_f, ln2));
        unsafe { vst1q_f32(xs.as_mut_ptr().add(i), out) };
        i += 4;
    }

    if i < len {
        scalar::log1p_inplace(&mut xs[i..]);
    }
}
