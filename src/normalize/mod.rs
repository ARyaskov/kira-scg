use kira_scio::SoaCscMatrix;

use crate::error::{Error, Result};
use crate::simd;

#[derive(Debug, Clone, Copy)]
pub struct NormalizeConfig {
    pub scale_factor: f32,
}

/// In-place library-size scaling + log1p. Single fused pass per column.
pub fn log_normalize_csc(
    matrix: &mut SoaCscMatrix,
    scale_factor: f32,
    threads_enabled: bool,
) -> Result<()> {
    log_normalize_with_counts(matrix, None, scale_factor, threads_enabled)
}

pub(crate) fn log_normalize_with_counts(
    matrix: &mut SoaCscMatrix,
    counts: Option<&[u64]>,
    scale_factor: f32,
    threads_enabled: bool,
) -> Result<()> {
    if !(scale_factor.is_finite() && scale_factor > 0.0) {
        return Err(Error::invalid("scale_factor must be finite and > 0"));
    }

    let col_ptr = &matrix.col_ptr;
    let values = matrix.values.as_mut_slice();

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        if threads_enabled {
            let n_cols = matrix.n_cells;
            let columns = build_column_views(values, col_ptr, n_cols);
            columns
                .into_par_iter()
                .enumerate()
                .for_each(|(cell, slice)| {
                    let counts = counts.map(|values| &values[col_ptr[cell]..col_ptr[cell + 1]]);
                    process_column(slice, counts, scale_factor);
                });
            return Ok(());
        }
    }

    #[cfg(not(feature = "threads"))]
    {
        let _ = threads_enabled;
    }

    let n_cols = matrix.n_cells;
    for c in 0..n_cols {
        let start = col_ptr[c];
        let end = col_ptr[c + 1];
        process_column(
            &mut values[start..end],
            counts.map(|v| &v[start..end]),
            scale_factor,
        );
    }
    Ok(())
}

#[inline]
fn process_column(slice: &mut [f32], counts: Option<&[u64]>, scale_factor: f32) {
    if slice.is_empty() {
        return;
    }
    let total: f64 = match counts {
        Some(values) => values.iter().map(|&value| value as f64).sum(),
        None => slice.iter().map(|&value| f64::from(value)).sum(),
    };
    if total <= 0.0 {
        return;
    }
    let inv = f64::from(scale_factor) / total;
    if let Some(counts) = counts {
        for (value, &count) in slice.iter_mut().zip(counts) {
            *value = (count as f64 * inv) as f32;
        }
    } else {
        for value in slice.iter_mut() {
            *value = (f64::from(*value) * inv) as f32;
        }
    }
    simd::log1p_inplace(slice);
}

/// Disjoint per-column mutable windows via repeated `split_at_mut`. Safe, no aliasing.
#[cfg(feature = "threads")]
fn build_column_views<'a>(
    mut values: &'a mut [f32],
    col_ptr: &[usize],
    n_cols: usize,
) -> Vec<&'a mut [f32]> {
    let mut out: Vec<&'a mut [f32]> = Vec::with_capacity(n_cols);
    let mut consumed: usize = 0;
    for c in 0..n_cols {
        let start = col_ptr[c];
        let end = col_ptr[c + 1];
        debug_assert!(start >= consumed, "col_ptr not monotonic");
        let skip = start - consumed;
        if skip > 0 {
            let (_, rest) = values.split_at_mut(skip);
            values = rest;
        }
        let take = end - start;
        let (col_slice, rest) = values.split_at_mut(take);
        values = rest;
        out.push(col_slice);
        consumed = end;
    }
    out
}
