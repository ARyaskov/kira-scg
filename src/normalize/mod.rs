use crate::Matrix;

use crate::error::{Error, Result};
use crate::simd;

#[derive(Debug, Clone, Copy)]
pub struct NormalizeConfig {
    pub scale_factor: f32,
}

/// Apply library-size scaling and log1p, replacing only the values on success.
pub fn log_normalize_csc(
    matrix: &mut Matrix,
    scale_factor: f32,
    threads_enabled: bool,
) -> Result<()> {
    if matrix.values().iter().any(|&value| value < 0.0) {
        return Err(Error::invalid("normalization requires non-negative counts"));
    }
    log_normalize_with_counts(matrix, None, scale_factor, threads_enabled)
}

pub(crate) fn log_normalize_with_counts(
    matrix: &mut Matrix,
    counts: Option<&[u64]>,
    scale_factor: f32,
    threads_enabled: bool,
) -> Result<()> {
    if !(scale_factor.is_finite() && scale_factor > 0.0) {
        return Err(Error::invalid("scale_factor must be finite and > 0"));
    }

    let col_ptr = matrix.col_ptr();
    let mut values = matrix.values().to_vec();
    normalize_values(&mut values, col_ptr, counts, scale_factor, threads_enabled);
    matrix
        .replace_values(values)
        .map_err(|error| Error::invalid(format!("invalid normalized CSC: {error}")))
}

fn normalize_values(
    values: &mut [f32],
    col_ptr: &[u64],
    counts: Option<&[u64]>,
    scale_factor: f32,
    threads_enabled: bool,
) {
    let process = |cell, slice: &mut [f32]| {
        let count_slice = counts.map(|counts| &counts[column_range(col_ptr, cell)]);
        process_column(slice, count_slice, scale_factor);
    };

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        if threads_enabled {
            let mut tail = values;
            let mut blocks = Vec::new();
            for first in (0..col_ptr.len() - 1).step_by(512) {
                let end = (first + 512).min(col_ptr.len() - 1);
                let (block, rest) = tail.split_at_mut((col_ptr[end] - col_ptr[first]) as usize);
                blocks.push((first, end, block));
                tail = rest;
            }
            blocks.into_par_iter().for_each(|(first, end, block)| {
                let base = col_ptr[first] as usize;
                for cell in first..end {
                    let range = column_range(col_ptr, cell);
                    process(cell, &mut block[range.start - base..range.end - base]);
                }
            });
            return;
        }
    }

    #[cfg(not(feature = "threads"))]
    let _ = threads_enabled;

    for cell in 0..col_ptr.len() - 1 {
        process(cell, &mut values[column_range(col_ptr, cell)]);
    }
}

fn column_range(col_ptr: &[u64], cell: usize) -> std::ops::Range<usize> {
    // The validated CSC tail bounds every offset by the number of stored values.
    col_ptr[cell] as usize..col_ptr[cell + 1] as usize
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
