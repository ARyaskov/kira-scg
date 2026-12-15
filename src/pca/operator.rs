//! PCA over reproducible forward and transposed linear operators.

use std::{ops::Range, time::Instant};

use faer::linalg::{matmul::matmul, solvers::Svd};
use faer::{Accum, Mat, MatRef, Par};
use rand::SeedableRng;
use rand_distr::{Distribution, StandardNormal};
use serde::Serialize;

use crate::pipeline::log_step;
use crate::{Error, Result};

use super::{PCAConfig, PCAResult};

/// A cells-by-selected-features matrix. Implementations must use the same
/// transformed values for both products, block extraction, and the squared norm.
pub trait LinearOperator: Sync {
    fn nrows(&self) -> usize;
    fn ncols(&self) -> usize;
    fn multiply(&self, rhs: &Mat<f64>, parallelism: Par) -> Result<Mat<f64>>;
    fn transpose_multiply(&self, rhs: &Mat<f64>, parallelism: Par) -> Result<Mat<f64>>;
    fn block(
        &self,
        rows: Range<usize>,
        cols: Range<usize>,
        memory_budget_bytes: usize,
    ) -> Result<Mat<f64>>;
    fn sum_squares(&self) -> f64;
}

#[derive(Debug, Clone, Copy)]
pub struct OperatorPcaConfig {
    pub pca: PCAConfig,
    pub seed: u64,
    pub exact: bool,
    pub weight_scores: bool,
    /// Budget for estimated PCA workspace, excluding the input operator.
    pub memory_budget_bytes: usize,
}

#[derive(Debug, Serialize)]
pub struct PcaDiagnostics {
    /// Number of orthonormal sketch columns, zero for dense SVD.
    pub sketch_columns: usize,
    /// Number of returned singular values above the numerical tolerance.
    pub retained_numerical_rank: usize,
    pub relative_reconstruction_error: f64,
    /// Largest absolute entry of V^T V - I using the returned loadings.
    pub max_loading_orthogonality_error: f64,
}

pub struct OperatorPcaResult {
    pub pca: PCAResult,
    pub singular_values: Vec<f64>,
    pub cumulative_explained_variance: Vec<f64>,
    pub diagnostics: PcaDiagnostics,
}

impl OperatorPcaResult {
    pub fn component_standard_deviations(&self) -> impl Iterator<Item = f32> + '_ {
        self.pca.explained_variance.iter().map(|v| v.sqrt())
    }

    /// Return source feature indices in descending and ascending loading order.
    pub fn top_genes(&self, component: usize, limit: usize) -> Result<(Vec<usize>, Vec<usize>)> {
        let width = self.pca.genes.len();
        let values = component
            .checked_mul(width)
            .and_then(|start| {
                start
                    .checked_add(width)
                    .and_then(|end| self.pca.components.get(start..end))
            })
            .ok_or_else(|| Error::invalid("PCA component is out of range"))?;
        let select = |positive| {
            let mut indices: Vec<_> = (0..width)
                .filter(|&i| {
                    if positive {
                        values[i] > 0.0
                    } else {
                        values[i] < 0.0
                    }
                })
                .collect();
            indices.sort_unstable_by(|&a, &b| {
                values[b]
                    .abs()
                    .total_cmp(&values[a].abs())
                    .then(self.pca.genes[a].cmp(&self.pca.genes[b]))
            });
            indices
                .into_iter()
                .take(limit)
                .map(|i| self.pca.genes[i])
                .collect()
        };
        Ok((select(true), select(false)))
    }
}

pub fn run_operator_pca(
    projection: &impl LinearOperator,
    genes: &[usize],
    config: OperatorPcaConfig,
) -> Result<OperatorPcaResult> {
    run(projection, genes, config, false, false)
}

/// Retain successive power iterates in a block Krylov space. When the
/// expanded sketch cannot fit, use the original final-iterate algorithm.
/// Diagnostics report the actual width so callers can detect this case.
pub fn run_krylov_pca(
    projection: &impl LinearOperator,
    genes: &[usize],
    config: OperatorPcaConfig,
) -> Result<OperatorPcaResult> {
    run(projection, genes, config, false, true)
}

pub(super) fn run(
    projection: &impl LinearOperator,
    genes: &[usize],
    config: OperatorPcaConfig,
    legacy: bool,
    krylov: bool,
) -> Result<OperatorPcaResult> {
    let requested_width = config.pca.requested_width()?;
    let rows = projection.nrows();
    let cols = projection.ncols();
    if rows < 2 || cols == 0 || genes.len() != cols {
        return Err(Error::invalid(
            "PCA requires at least two cells and a matching nonempty list of features",
        ));
    }
    let rank_bound = cols.min(if legacy { rows - 1 } else { rows });
    let width = requested_width.min(rank_bound);
    let count = config.pca.components.min(width);

    let padded = |n: usize| n.checked_add(15).map(|size| size & !15);
    // Include simultaneous sketch matrices, QR/SVD work, and output vectors.
    let workspace = |sketch: usize| {
        padded(rows)?
            .checked_add(padded(cols)?)?
            .checked_add(padded(sketch)?)?
            .checked_mul(sketch)?
            .checked_mul(8 * size_of::<f64>())
    };
    let expected = if config.exact {
        workspace(rows.min(cols))
    } else {
        workspace(width)
    };
    if !expected.is_some_and(|size| size <= config.memory_budget_bytes.min(isize::MAX as usize)) {
        return Err(Error::invalid(
            "PCA workspace estimate exceeds the memory budget",
        ));
    }

    // Keep the original random draw, block width and number of power
    // iterations. The expanded subspace contains the final iterate and can
    // also resolve nearby singular vectors suppressed by power iteration.
    let expanded = config
        .pca
        .power_iters
        .checked_add(1)
        .and_then(|blocks| width.checked_mul(blocks))
        .filter(|&w| krylov && !config.exact && w > width && w <= rank_bound)
        .filter(|&w| {
            workspace(w)
                .is_some_and(|bytes| bytes <= config.memory_budget_bytes.min(isize::MAX as usize))
        });
    let par = parallelism();
    let (range, svd) = if config.exact {
        let matrix = projection.block(0..rows, 0..cols, config.memory_budget_bytes)?;
        (None, thin_svd(matrix.as_ref())?)
    } else {
        let mut rng = rand::rngs::StdRng::seed_from_u64(config.seed);
        let omega = Mat::from_fn(cols, width, |_, _| StandardNormal.sample(&mut rng));
        let orthogonalize = |matrix: Mat<f64>| {
            let started = Instant::now();
            let q = matrix.qr().compute_thin_Q();
            log_step("pca-qr", started, "");
            q
        };
        let started = Instant::now();
        let sample = projection.multiply(&omega, par)?;
        log_step("pca-forward", started, "");
        drop(omega);
        let mut q = orthogonalize(sample);
        let mut history = expanded.map(|w| Mat::<f64>::zeros(rows, w));
        for step in 0..config.pca.power_iters {
            if let Some(blocks) = &mut history {
                blocks
                    .as_mut()
                    .subcols_mut(step * width, width)
                    .copy_from(&q);
            }
            let started = Instant::now();
            let dual = projection.transpose_multiply(&q, par)?;
            log_step("pca-transpose", started, "");
            let z = orthogonalize(dual);
            let started = Instant::now();
            let sample = projection.multiply(&z, par)?;
            log_step("pca-forward", started, "");
            q = orthogonalize(sample);
        }
        if let Some(mut blocks) = history {
            let last = blocks.ncols() - width;
            blocks.as_mut().subcols_mut(last, width).copy_from(&q);
            q = orthogonalize(blocks);
        }
        let started = Instant::now();
        let bt = projection.transpose_multiply(&q, par)?;
        log_step("pca-transpose", started, "");
        (Some(q), thin_svd(bt.transpose())?)
    };

    let started = Instant::now();
    let singular_values: Vec<_> = (0..count).map(|i| svd.S()[i]).collect();
    let mut scores = vec![0.0f32; rows * count];
    let u = svd.U().subcols(0, count);
    let write_scores = |basis: MatRef<'_, f64>, output: &mut [f32]| {
        for (row, target) in output.chunks_exact_mut(count).enumerate() {
            for (component, value) in target.iter_mut().enumerate() {
                let weight = if config.weight_scores {
                    singular_values[component]
                } else {
                    1.0
                };
                *value = (basis[(row, component)] * weight) as f32;
            }
        }
    };
    if let Some(q) = range {
        let block_size = rows.min(8192);
        let mut block = Mat::<f64>::zeros(block_size, count);
        for (batch, output) in scores.chunks_mut(block_size * count).enumerate() {
            let block_rows = output.len() / count;
            matmul(
                block.as_mut().subrows_mut(0, block_rows),
                Accum::Replace,
                q.as_ref().subrows(batch * block_size, block_rows),
                u,
                1.0,
                par,
            );
            write_scores(block.as_ref().subrows(0, block_rows), output);
        }
    } else {
        write_scores(u, &mut scores);
    }
    log_step("pca-scores", started, "");

    let energy = projection.sum_squares();
    if !energy.is_finite() || energy < 0.0 {
        return Err(Error::invalid("PCA operator has invalid squared norm"));
    }
    let component_energy: Vec<_> = singular_values.iter().map(|s| s * s).collect();
    let mut cumulative = 0.0;
    let mut cumulative_explained_variance = Vec::with_capacity(count);
    let explained_variance_ratio = component_energy
        .iter()
        .map(|v| {
            let ratio = if energy > 0.0 { v / energy } else { 0.0 };
            cumulative += ratio;
            cumulative_explained_variance.push(cumulative);
            ratio as f32
        })
        .collect();
    let explained_variance = component_energy
        .iter()
        .map(|v| (v / (rows - 1) as f64) as f32)
        .collect();
    let components: Vec<f32> = (0..count)
        .flat_map(|component| {
            (0..cols).map({
                let loadings = svd.V();
                move |gene| loadings[(gene, component)] as f32
            })
        })
        .collect();

    let tolerance = (rows.max(cols) as f64) * f64::EPSILON * singular_values[0];
    let mut max_loading_orthogonality_error = 0.0f64;
    if !legacy {
        for i in 0..count {
            for j in 0..=i {
                let dot: f64 = (0..cols)
                    .map(|k| {
                        f64::from(components[i * cols + k]) * f64::from(components[j * cols + k])
                    })
                    .sum();
                max_loading_orthogonality_error = max_loading_orthogonality_error
                    .max((dot - if i == j { 1.0 } else { 0.0 }).abs());
            }
        }
    }
    Ok(OperatorPcaResult {
        pca: PCAResult {
            components,
            genes: genes.to_owned(),
            scores,
            explained_variance,
            explained_variance_ratio,
        },
        diagnostics: PcaDiagnostics {
            sketch_columns: if config.exact {
                0
            } else {
                expanded.unwrap_or(width)
            },
            retained_numerical_rank: singular_values
                .iter()
                .filter(|&&sigma| sigma > tolerance)
                .count(),
            relative_reconstruction_error: if energy == 0.0 {
                0.0
            } else {
                (1.0 - cumulative).max(0.0).sqrt()
            },
            max_loading_orthogonality_error,
        },
        singular_values,
        cumulative_explained_variance,
    })
}

fn thin_svd(matrix: MatRef<'_, f64>) -> Result<Svd<f64>> {
    let started = Instant::now();
    let svd =
        Svd::new_thin(matrix).map_err(|error| Error::linalg("pca:svd", format!("{error:?}")))?;
    log_step("pca-svd", started, "");
    Ok(svd)
}

pub(crate) fn parallelism() -> Par {
    #[cfg(feature = "threads")]
    if rayon::current_num_threads() > 1 {
        return Par::rayon(0);
    }
    Par::Seq
}
