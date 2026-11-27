//! Vectorized `ln(1 + x)` for non-negative `f32` slices.
//!
//! Algorithm: `y = 1+x` → split mantissa `m ∈ [√2/2, √2)` and exp `e`
//! via sqrt(2) range reduction → `ln(m) = 2·z·Σ z^{2k}/(2k+1)` with
//! `z = (m-1)/(m+1)` (Horner+FMA) → `e·ln(2) + ln(m)`.
//! Add a first-order correction for the rounding of `1 + x`.

pub mod scalar;

#[cfg(target_arch = "x86_64")]
mod avx2;
#[cfg(target_arch = "aarch64")]
mod neon;

use std::sync::OnceLock;

type LogFn = fn(&mut [f32]);

#[derive(Copy, Clone)]
struct Backend {
    name: &'static str,
    func: LogFn,
}

static BACKEND: OnceLock<Backend> = OnceLock::new();

#[inline]
fn backend() -> &'static Backend {
    BACKEND.get_or_init(detect_backend)
}

#[inline]
pub fn log1p_inplace(xs: &mut [f32]) {
    (backend().func)(xs)
}

#[inline]
pub fn backend_name() -> &'static str {
    backend().name
}

fn detect_backend() -> Backend {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
        {
            return Backend {
                name: "avx2+fma",
                func: avx2::log1p_inplace,
            };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Backend {
                name: "neon",
                func: neon::log1p_inplace,
            };
        }
    }
    Backend {
        name: "scalar",
        func: scalar::log1p_inplace,
    }
}
