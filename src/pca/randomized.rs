//! Randomized PCA with implicit centering: Y = XΩ, Q = qr(Y), B = QᵀX.

use faer::linalg::matmul::matmul;
use faer::linalg::solvers::Svd;
use faer::{Accum, Mat, MatRef, Par};
use rand::SeedableRng;
use rand_distr::{Distribution, StandardNormal};

use crate::hvg::HVGResult;
use crate::pca::{PCAConfig, PCAResult};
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
    let mut q = projection.multiply(&omega, par).qr().compute_thin_Q();
    drop(omega);

    for _ in 0..config.power_iters {
        let z = projection.transpose_multiply(&q, par).qr().compute_thin_Q();
        q = projection.multiply(&z, par).qr().compute_thin_Q();
    }

    let bt = projection.transpose_multiply(&q, par);
    let svd = Svd::new_thin(bt.transpose())
        .map_err(|error| Error::linalg("pca:svd", format!("{error:?}")))?;
    drop(bt);

    let mut scores = Mat::<f64>::zeros(n_cells, n_components);
    matmul(
        scores.as_mut(),
        Accum::Replace,
        q.as_ref(),
        svd.U().subcols(0, n_components),
        1.0,
        par,
    );
    let mut explained_variance = Vec::with_capacity(n_components);
    let mut explained_variance_ratio = Vec::with_capacity(n_components);
    for (component, scores) in scores.col_iter_mut().enumerate() {
        let sigma = svd.S()[component];
        let sum_squares = sigma * sigma;
        explained_variance.push((sum_squares / (n_cells - 1) as f64) as f32);
        let ratio = if projection.sum_squares > 0.0 {
            sum_squares / projection.sum_squares
        } else {
            0.0
        };
        explained_variance_ratio.push(ratio as f32);
        for score in scores.iter_mut() {
            *score *= sigma;
        }
    }
    Ok(PCAResult {
        components: row_major(svd.V().subcols(0, n_components).transpose()),
        genes,
        scores: row_major(scores.as_ref()),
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
        let mut gene_map = vec![usize::MAX; matrix.n_genes];
        for (selected, &gene) in genes.iter().enumerate() {
            gene_map[gene] = selected;
        }
        let mut means = vec![0.0; genes.len()];
        let mut uncentered_sum_squares = 0.0;
        for (&gene, &value) in matrix.row_idx.iter().zip(&matrix.values) {
            let gene = gene_map[gene];
            if gene != usize::MAX {
                let value = f64::from(value);
                means[gene] += value;
                uncentered_sum_squares += value * value;
            }
        }
        let n_cells = matrix.n_cells as f64;
        for mean in &mut means {
            *mean /= n_cells;
        }
        let correction = n_cells * means.iter().map(|mean| mean * mean).sum::<f64>();
        let sum_squares = (uncentered_sum_squares - correction).max(0.0);
        Self {
            matrix,
            gene_map,
            means,
            sum_squares,
        }
    }

    fn cell_values(&self, cell: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let range = self.matrix.col_ptr[cell]..self.matrix.col_ptr[cell + 1];
        self.matrix.row_idx[range.clone()]
            .iter()
            .zip(&self.matrix.values[range])
            .filter_map(|(&gene, &value)| {
                let gene = self.gene_map[gene];
                (gene != usize::MAX).then_some((gene, f64::from(value)))
            })
    }

    fn multiply(&self, rhs: &Mat<f64>, par: Par) -> Mat<f64> {
        project_columns(self.matrix.n_cells, rhs, par, |weights, out| {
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
