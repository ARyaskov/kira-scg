use kira_scio::SoaCscMatrix;

use crate::error::{Error, Result};

/// Per-gene population mean & variance via direct Welford over the CSC,
/// with Chan's batch-merge to fold in the implicit zeros.
pub fn gene_mean_variance(matrix: &SoaCscMatrix) -> Result<(Vec<f32>, Vec<f32>)> {
    let n_genes = matrix.n_genes;
    let n_cells = matrix.n_cells;
    if n_cells == 0 {
        return Err(Error::invalid("n_cells is zero"));
    }

    let nz = nonzero_welford(
        n_genes,
        n_cells,
        &matrix.col_ptr,
        &matrix.row_idx,
        &matrix.values,
    );

    let denom = n_cells as f32;
    let mut means = vec![0f32; n_genes];
    let mut vars = vec![0f32; n_genes];

    for g in 0..n_genes {
        let GeneAcc { count, mean, m2 } = nz[g];
        if count == 0 {
            continue;
        }
        let n = count as f32;
        let k = (n_cells as u64 - count) as f32;
        let total = n + k;
        // Chan merge with the all-zero batch (delta = mean, M2_B = 0).
        let m2_total = m2 + mean * mean * (n * k / total);
        means[g] = (mean * n) / total;
        vars[g] = m2_total / denom;
    }

    Ok((means, vars))
}

#[derive(Clone, Copy, Debug, Default)]
struct GeneAcc {
    count: u64,
    mean: f32,
    m2: f32,
}

impl GeneAcc {
    #[inline(always)]
    fn push(&mut self, x: f32) {
        self.count += 1;
        let delta = x - self.mean;
        self.mean += delta / self.count as f32;
        let delta2 = x - self.mean;
        self.m2 += delta * delta2;
    }

    #[cfg(feature = "threads")]
    #[inline(always)]
    fn merge(&mut self, other: &Self) {
        if other.count == 0 {
            return;
        }
        if self.count == 0 {
            *self = *other;
            return;
        }
        let n_a = self.count as f32;
        let n_b = other.count as f32;
        let n_total = n_a + n_b;
        let delta = other.mean - self.mean;
        let new_mean = self.mean + delta * (n_b / n_total);
        let new_m2 = self.m2 + other.m2 + delta * delta * (n_a * n_b / n_total);
        self.count += other.count;
        self.mean = new_mean;
        self.m2 = new_m2;
    }
}

fn nonzero_welford(
    n_genes: usize,
    n_cells: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
    values: &[f32],
) -> Vec<GeneAcc> {
    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        (0..n_cells)
            .into_par_iter()
            .fold(
                || vec![GeneAcc::default(); n_genes],
                |mut acc, c| {
                    let start = col_ptr[c];
                    let end = col_ptr[c + 1];
                    for i in start..end {
                        let g = row_idx[i];
                        acc[g].push(values[i]);
                    }
                    acc
                },
            )
            .reduce(
                || vec![GeneAcc::default(); n_genes],
                |mut a, b| {
                    for (x, y) in a.iter_mut().zip(b.iter()) {
                        x.merge(y);
                    }
                    a
                },
            )
    }

    #[cfg(not(feature = "threads"))]
    {
        let mut acc = vec![GeneAcc::default(); n_genes];
        for c in 0..n_cells {
            let start = col_ptr[c];
            let end = col_ptr[c + 1];
            for i in start..end {
                let g = row_idx[i];
                acc[g].push(values[i]);
            }
        }
        acc
    }
}
