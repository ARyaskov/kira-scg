use crate::error::{Error, Result};
use crate::simd;
use crate::sparse::SparseCSC;

#[derive(Debug, Clone, Copy)]
pub struct NormalizeConfig {
    pub scale_factor: f32,
}

pub fn log_normalize_csc(
    matrix: &mut SparseCSC,
    scale_factor: f32,
    threads_enabled: bool,
) -> Result<()> {
    if scale_factor <= 0.0 {
        return Err(Error::invalid("scale_factor must be > 0"));
    }

    let n_cols = matrix.n_cols;
    let col_ptr = &matrix.col_ptr;
    let values = &matrix.values;
    let mut totals = vec![0f32; n_cols];

    #[cfg(feature = "threads")]
    if threads_enabled {
        use rayon::prelude::*;
        totals.par_iter_mut().enumerate().for_each(|(c, out)| {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let mut sum = 0f32;
            for &v in &values[start..end] {
                sum += v;
            }
            *out = if sum > 0.0 { sum } else { 1.0 };
        });
    } else {
        for c in 0..n_cols {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let mut sum = 0f32;
            for &v in &values[start..end] {
                sum += v;
            }
            totals[c] = if sum > 0.0 { sum } else { 1.0 };
        }
    }

    #[cfg(not(feature = "threads"))]
    {
        let _ = threads_enabled;
        for c in 0..n_cols {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let mut sum = 0f32;
            for &v in &values[start..end] {
                sum += v;
            }
            totals[c] = if sum > 0.0 { sum } else { 1.0 };
        }
    }

    #[cfg(feature = "threads")]
    if threads_enabled {
        use rayon::prelude::*;
        let values_ptr = matrix.values.as_mut_ptr() as usize;
        (0..n_cols).into_par_iter().for_each(|c| unsafe {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let inv = scale_factor / totals[c];
            let ptr = values_ptr as *mut f32;
            let slice = std::slice::from_raw_parts_mut(ptr.add(start), end - start);
            for v in slice.iter_mut() {
                *v *= inv;
            }
            simd::log1p_inplace(slice);
        });
        return Ok(());
    }

    let values = &mut matrix.values;
    for c in 0..n_cols {
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        let inv = scale_factor / totals[c];
        for v in &mut values[start..end] {
            *v *= inv;
        }
        simd::log1p_inplace(&mut values[start..end]);
    }

    Ok(())
}
