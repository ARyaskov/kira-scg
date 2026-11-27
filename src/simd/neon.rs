//! AArch64 NEON `log1p`. 4-wide; tail (`len % 4`) defers to scalar.

use core::arch::aarch64::*;

use crate::simd::scalar;

pub(super) fn log1p_inplace(xs: &mut [f32]) {
    // SAFETY: dispatcher only routes here on aarch64 with NEON.
    unsafe { log1p_inplace_neon(xs) }
}

#[target_feature(enable = "neon")]
unsafe fn log1p_inplace_neon(xs: &mut [f32]) {
    let ln2 = vdupq_n_f32(core::f32::consts::LN_2);
    let half = vdupq_n_f32(0.5);
    let one = vdupq_n_f32(1.0);
    let two = vdupq_n_f32(2.0);

    let c1 = vdupq_n_f32(1.0);
    let c3 = vdupq_n_f32(1.0 / 3.0);
    let c5 = vdupq_n_f32(1.0 / 5.0);
    let c7 = vdupq_n_f32(1.0 / 7.0);
    let c9 = vdupq_n_f32(1.0 / 9.0);
    let c11 = vdupq_n_f32(1.0 / 11.0);

    let exp_mask = vdupq_n_u32(0x7f80_0000);
    let mant_mask = vdupq_n_u32(0x007f_ffff);
    let one_bits = vdupq_n_u32(0x3f80_0000);
    let bias = vdupq_n_s32(127);
    let sqrt2_bits = vdupq_n_u32(0x3fb5_04f3);

    let len = xs.len();
    let chunks = len / 4;

    for chunk in 0..chunks {
        let off = chunk * 4;
        // SAFETY: `off + 4 <= len` by construction of `chunks`.
        let x = unsafe { vld1q_f32(xs.as_ptr().add(off)) };
        let y = vaddq_f32(one, x);
        let bits = vreinterpretq_u32_f32(y);

        let exp_raw = vshrq_n_u32(vandq_u32(bits, exp_mask), 23);
        let exp_i = vsubq_s32(vreinterpretq_s32_u32(exp_raw), bias);

        let m_bits = vorrq_u32(vandq_u32(bits, mant_mask), one_bits);
        let mut m = vreinterpretq_f32_u32(m_bits);
        let mut e = vcvtq_f32_s32(exp_i);

        // m > sqrt(2): halve m, bump e.
        let cmp = vcgtq_u32(m_bits, sqrt2_bits);
        let m_half = vmulq_f32(m, half);
        m = vbslq_f32(cmp, m_half, m);
        let inc_bits = vandq_u32(cmp, vreinterpretq_u32_f32(one));
        e = vaddq_f32(e, vreinterpretq_f32_u32(inc_bits));

        let z = vdivq_f32(vsubq_f32(m, one), vaddq_f32(m, one));
        let z2 = vmulq_f32(z, z);

        // vfmaq_f32(a, b, c) -> a + b*c
        let mut p = c11;
        p = vfmaq_f32(c9, p, z2);
        p = vfmaq_f32(c7, p, z2);
        p = vfmaq_f32(c5, p, z2);
        p = vfmaq_f32(c3, p, z2);
        p = vfmaq_f32(c1, p, z2);

        let log_m = vmulq_f32(two, vmulq_f32(z, p));
        let error = vsubq_f32(x, vsubq_f32(y, one));
        let out = vaddq_f32(vfmaq_f32(log_m, e, ln2), vdivq_f32(error, y));

        // SAFETY: same bound as the load.
        unsafe { vst1q_f32(xs.as_mut_ptr().add(off), out) };
    }

    let tail_start = chunks * 4;
    if tail_start < len {
        scalar::log1p_inplace(&mut xs[tail_start..]);
    }
}
