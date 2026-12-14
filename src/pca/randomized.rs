//! Randomized PCA with implicit centering and a sparse range finder.

use std::time::Instant;

use faer::linalg::matmul::matmul;
use faer::linalg::solvers::Svd;
use faer::{Accum, Mat, MatRef, Par};
use rand::SeedableRng;
use rand_distr::{Distribution, StandardNormal};

use crate::hvg::HVGResult;
use crate::pca::{PCAConfig, PCAResult};
use crate::pipeline::log_step;
use crate::stats::{Moments, cell_range};
use crate::types::Dataset;
use crate::{Error, Matrix, Result};

pub fn run_randomized_pca(
    dataset: &Dataset,
    hvg: &HVGResult,
    config: PCAConfig,
) -> Result<PCAResult> {
    let requested_width = config.requested_width()?;
    let n_cells = dataset.n_cells();
    if n_cells < 2 {
        return Err(Error::invalid("PCA requires at least two cells"));
    }
    if hvg.highly_variable.len() != dataset.n_genes() {
        return Err(Error::invalid("HVG mask length does not match dataset"));
    }
    let genes: Vec<_> = hvg
        .highly_variable
        .iter()
        .enumerate()
        .filter_map(|(gene, &keep)| keep.then_some(gene))
        .collect();
    let n_hvg = genes.len();
    if n_hvg == 0 {
        return Err(Error::invalid("no HVGs selected"));
    }
    let width = requested_width.min(n_hvg).min(n_cells - 1);
    let n_components = config.components.min(width);
    n_cells
        .max(n_hvg)
        .checked_mul(width)
        .and_then(|size| size.checked_mul(size_of::<f64>()))
        .filter(|&bytes| bytes <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("PCA sketch dimensions exceed the addressable range"))?;

    #[cfg(feature = "threads")]
    let par = if rayon::current_num_threads() > 1 {
        Par::rayon(0)
    } else {
        Par::Seq
    };
    #[cfg(not(feature = "threads"))]
    let par = Par::Seq;

    let projection = CenteredExpression::new(dataset.matrix(), &genes);
    let mut rng = rand::rngs::StdRng::seed_from_u64(0x5EED_5EED);
    let omega = Mat::from_fn(n_hvg, width, |_, _| StandardNormal.sample(&mut rng));
    let orthogonalize = |matrix: Mat<f64>| {
        let started = Instant::now();
        let q = matrix.qr().compute_thin_Q();
        log_step("pca-qr", started, "");
        q
    };
    let mut q = orthogonalize(projection.multiply(&omega, par));
    drop(omega);

    for _ in 0..config.power_iters {
        let z = orthogonalize(projection.transpose_multiply(&q, par));
        q = orthogonalize(projection.multiply(&z, par));
    }

    let bt = projection.transpose_multiply(&q, par);
    let svd_started = Instant::now();
    let svd = Svd::new_thin(bt.transpose())
        .map_err(|error| Error::linalg("pca:svd", format!("{error:?}")))?;
    drop(bt);
    log_step("pca-svd", svd_started, "");

    let started = Instant::now();
    let mut scores = vec![0.0f32; n_cells * n_components];
    let block_size = n_cells.min(8192);
    let mut block = Mat::<f64>::zeros(block_size, n_components);
    for (batch, output) in scores.chunks_mut(block_size * n_components).enumerate() {
        let rows = output.len() / n_components;
        matmul(
            block.as_mut().subrows_mut(0, rows),
            Accum::Replace,
            q.as_ref().subrows(batch * block_size, rows),
            svd.U().subcols(0, n_components),
            1.0,
            par,
        );
        for (row, target) in output.chunks_exact_mut(n_components).enumerate() {
            for (col, value) in target.iter_mut().enumerate() {
                *value = (block[(row, col)] * svd.S()[col]) as f32;
            }
        }
    }
    log_step("pca-scores", started, "");
    let mut explained_variance = Vec::with_capacity(n_components);
    let mut explained_variance_ratio = Vec::with_capacity(n_components);
    for component in 0..n_components {
        let sigma = svd.S()[component];
        let sum_squares = sigma * sigma;
        explained_variance.push((sum_squares / (n_cells - 1) as f64) as f32);
        let ratio = if projection.sum_squares > 0.0 {
            sum_squares / projection.sum_squares
        } else {
            0.0
        };
        explained_variance_ratio.push(ratio as f32);
    }
    Ok(PCAResult {
        components: row_major(svd.V().subcols(0, n_components).transpose()),
        genes,
        scores,
        explained_variance,
        explained_variance_ratio,
    })
}

struct CenteredExpression<'a> {
    matrix: &'a Matrix,
    gene_map: Vec<usize>,
    means: Vec<f64>,
    sum_squares: f64,
}

impl<'a> CenteredExpression<'a> {
    fn new(matrix: &'a Matrix, genes: &[usize]) -> Self {
        let mut gene_map = vec![usize::MAX; matrix.n_genes()];
        for (selected, &gene) in genes.iter().enumerate() {
            gene_map[gene] = selected;
        }
        let mut moments = vec![Moments::default(); genes.len()];
        for (&gene, &value) in matrix.row_idx().iter().zip(matrix.values()) {
            let gene = gene_map[gene as usize];
            if gene != usize::MAX {
                moments[gene].push(f64::from(value));
            }
        }
        let mut means = Vec::with_capacity(genes.len());
        let mut sum_squares = 0.0;
        for moments in moments {
            let including_zeros = moments
                .with_zeros(matrix.n_cells())
                .expect("canonical CSC contains at most one expression value per cell");
            means.push(including_zeros.mean().unwrap_or_default());
            sum_squares +=
                including_zeros.population_variance().unwrap_or_default() * matrix.n_cells() as f64;
        }
        Self {
            matrix,
            gene_map,
            means,
            sum_squares,
        }
    }

    fn cell_values(&self, cell: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let range = cell_range(self.matrix, cell);
        self.matrix.row_idx()[range.clone()]
            .iter()
            .zip(&self.matrix.values()[range])
            .filter_map(|(&gene, &value)| {
                let gene = self.gene_map[gene as usize];
                (gene != usize::MAX).then_some((gene, f64::from(value)))
            })
    }

    fn multiply(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        let start = Instant::now();
        let output = if rhs.ncols() < SKETCH_BLOCK {
            self.multiply_columns(rhs, par)
        } else {
            self.multiply_blocks(rhs, par)
        };
        log_step("pca-forward", start, "");
        output
    }

    fn multiply_columns(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        project_columns(self.matrix.n_cells(), rhs, par, |weights, out| {
            let shift = self
                .means
                .iter()
                .zip(weights)
                .map(|(mean, weight)| mean * weight)
                .sum::<f64>();
            for (cell, value) in out.iter_mut().enumerate() {
                *value = self
                    .cell_values(cell)
                    .fold(-shift, |sum, (gene, count)| sum + count * weights[gene]);
            }
        })
    }

    fn transpose_multiply(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        let start = Instant::now();
        let output = if rhs.ncols() < SKETCH_BLOCK {
            self.transpose_multiply_columns(rhs, par)
        } else {
            self.transpose_multiply_blocks(rhs, par)
        };
        log_step("pca-transpose", start, "");
        output
    }

    fn transpose_multiply_columns(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        project_columns(self.means.len(), rhs, par, |weights, out| {
            let sum: f64 = weights.iter().sum();
            for (value, mean) in out.iter_mut().zip(&self.means) {
                *value = -mean * sum;
            }
            for (cell, &weight) in weights.iter().enumerate() {
                for (gene, count) in self.cell_values(cell) {
                    out[gene] += count * weight;
                }
            }
        })
    }

    fn multiply_blocks(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        project_blocks(self.matrix.n_cells(), rhs.ncols(), par, |start, output| {
            let source = block_columns(rhs, start, output.len());
            let weights: Vec<_> = (0..self.means.len())
                .map(|gene| source.map(|column| column[gene]))
                .collect();
            let mut shifts = [0.0; SKETCH_BLOCK];
            for (&mean, weights) in self.means.iter().zip(&weights) {
                for (shift, &weight) in shifts.iter_mut().zip(weights) {
                    *shift += mean * weight;
                }
            }
            for shift in &mut shifts {
                *shift = -*shift;
            }
            for cell in 0..self.matrix.n_cells() {
                let mut scores = shifts;
                for (gene, value) in self.cell_values(cell) {
                    for (score, &weight) in scores.iter_mut().zip(&weights[gene]) {
                        *score += value * weight;
                    }
                }
                for (column, score) in output.iter_mut().zip(scores) {
                    column[cell] = score;
                }
            }
        })
    }

    fn transpose_multiply_blocks(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        project_blocks(self.means.len(), rhs.ncols(), par, |start, output| {
            let weights = block_columns(rhs, start, output.len());
            let sums = weights.map(|column| column.iter().copied().sum::<f64>());
            let mut projected: Vec<_> = self
                .means
                .iter()
                .map(|mean| sums.map(|sum| -mean * sum))
                .collect();
            for cell in 0..self.matrix.n_cells() {
                let w = weights.map(|column| column[cell]);
                for (gene, value) in self.cell_values(cell) {
                    for (entry, weight) in projected[gene].iter_mut().zip(w) {
                        *entry += value * weight;
                    }
                }
            }
            for (gene, row) in projected.into_iter().enumerate() {
                for (column, value) in output.iter_mut().zip(row) {
                    column[gene] = value;
                }
            }
        })
    }
}

const SKETCH_BLOCK: usize = 4;

fn block_columns(rhs: &Mat<f64>, start: usize, width: usize) -> [&[f64]; SKETCH_BLOCK] {
    // The last block may be short. Extra lanes borrow its last column and their
    // results are discarded, preserving the fixed-size arithmetic in the hot loop.
    std::array::from_fn(|lane| rhs.col_as_slice(start + lane.min(width - 1)))
}

fn project_blocks(
    rows: usize,
    columns: usize,
    par: Par,
    fill: impl Fn(usize, &mut [&mut [f64]]) + Sync,
) -> Mat<f64> {
    let mut output = Mat::<f64>::zeros(rows, columns);
    let mut views: Vec<_> = output
        .col_iter_mut()
        .map(|out| {
            out.try_as_col_major_mut()
                .expect("owned matrix columns are contiguous")
                .as_slice_mut()
        })
        .collect();
    #[cfg(feature = "threads")]
    if matches!(par, Par::Rayon(_)) {
        use rayon::prelude::*;
        views
            .par_chunks_mut(SKETCH_BLOCK)
            .enumerate()
            .for_each(|(block, columns)| fill(block * SKETCH_BLOCK, columns));
        return output;
    }
    #[cfg(not(feature = "threads"))]
    let _ = par;
    for (block, columns) in views.chunks_mut(SKETCH_BLOCK).enumerate() {
        fill(block * SKETCH_BLOCK, columns);
    }
    output
}

fn project_columns(
    n_rows: usize,
    rhs: &Mat<f64>,
    par: Par,
    fill: impl Fn(&[f64], &mut [f64]) + Sync,
) -> Mat<f64> {
    let mut output = Mat::<f64>::zeros(n_rows, rhs.ncols());
    #[cfg(feature = "threads")]
    if matches!(par, Par::Rayon(_)) {
        use rayon::prelude::*;
        output
            .par_col_iter_mut()
            .enumerate()
            .for_each(|(column, out)| {
                fill(
                    rhs.col_as_slice(column),
                    out.try_as_col_major_mut()
                        .expect("owned matrix columns are contiguous")
                        .as_slice_mut(),
                )
            });
        return output;
    }
    #[cfg(not(feature = "threads"))]
    let _ = par;
    for (column, out) in output.col_iter_mut().enumerate() {
        fill(
            rhs.col_as_slice(column),
            out.try_as_col_major_mut()
                .expect("owned matrix columns are contiguous")
                .as_slice_mut(),
        );
    }
    output
}

fn row_major(matrix: MatRef<'_, f64>) -> Vec<f32> {
    (0..matrix.nrows())
        .flat_map(|row| (0..matrix.ncols()).map(move |column| matrix[(row, column)] as f32))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sketch_blocks_match_scalar_columns_with_sparse_hvg_selection() {
        let matrix = Matrix::try_from_csc(
            5,
            4,
            vec![0, 3, 4, 4, 5, 7],
            vec![0, 1, 3, 2, 0, 1, 3],
            vec![0.1, 1000.0, 5.0, 40.0, 0.5, 2000.0, 9.0],
        )
        .unwrap();
        let expression = CenteredExpression::new(&matrix, &[0, 2, 3]);
        let forward_weights =
            Mat::from_fn(3, 7, |row, col| (row as f64 + 0.37) * (col as f64 - 1.3));
        let transpose_weights =
            Mat::from_fn(5, 7, |row, col| (row as f64 + 0.2) * (col as f64 - 2.4));
        for (left, right) in [
            (
                expression.multiply_columns(&forward_weights, Par::Seq),
                expression.multiply_blocks(&forward_weights, Par::Seq),
            ),
            (
                expression.transpose_multiply_columns(&transpose_weights, Par::Seq),
                expression.transpose_multiply_blocks(&transpose_weights, Par::Seq),
            ),
        ] {
            for (left, right) in left.col_iter().zip(right.col_iter()) {
                for (left, right) in left.iter().zip(right.iter()) {
                    assert!((left - right).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn centered_norm_preserves_variation_near_a_large_offset() {
        let cells = 20_000usize;
        let mut values = vec![100_000_000.0; cells];
        values[0] += 8.0;
        let matrix = Matrix::try_from_csc(
            cells,
            1,
            (0..=cells as u64).collect(),
            vec![0; cells],
            values,
        )
        .unwrap();
        let expression = CenteredExpression::new(&matrix, &[0]);
        let expected = 64.0 * (1.0 - 1.0 / cells as f64);
        assert!((expression.sum_squares - expected).abs() < 1e-4);
    }
}
