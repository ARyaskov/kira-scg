//! Sparse gene-wise affine scaling with exact upper clipping.

mod kernels;
mod regression;
pub use regression::{
    Covariate, MissingCovariates, RegressedExpression, RegressionConfig, RegressionResult,
};

use faer::{Mat, Par};
use serde::{Deserialize, Serialize};
use std::ops::Range;

use crate::pca::LinearOperator;
use crate::stats::{Moments, cell_range};
use crate::{Error, Matrix, Result};

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ScalingConfig {
    pub center: bool,
    pub scale: bool,
    pub clip_max: Option<f64>,
}

impl Default for ScalingConfig {
    fn default() -> Self {
        Self {
            center: true,
            scale: true,
            clip_max: Some(10.0),
        }
    }
}

impl ScalingConfig {
    fn validate(self) -> Result<()> {
        if self.clip_max.is_some_and(|bound| !bound.is_finite()) {
            return Err(Error::invalid("scaling upper clip must be finite"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct ScalingParameters {
    pub gene: usize,
    pub mean: f64,
    pub sample_variance: f64,
    pub standard_deviation: f64,
    pub offset: f64,
    pub multiplier: f64,
    pub implicit_zero: f64,
}

impl ScalingParameters {
    fn from_moments(gene: usize, moments: Moments, cfg: ScalingConfig) -> Self {
        let mean = moments.mean().unwrap_or_default();
        let sample_variance = moments.sample_variance().unwrap_or_default().max(0.0);
        let count = moments.count();
        let denominator = if cfg.center {
            sample_variance.sqrt()
        } else if count > 1 {
            // Seurat/R's uncentered scale divides by the root sum of squares over n - 1.
            sample_variance
                .sqrt()
                .hypot(mean * (count as f64 / (count - 1) as f64).sqrt())
        } else {
            0.0
        };
        let multiplier = if cfg.scale {
            if denominator == 0.0 {
                0.0
            } else {
                denominator.recip()
            }
        } else {
            1.0
        };
        let offset = if cfg.center { -mean } else { 0.0 };
        let implicit_zero = clip(offset * multiplier, cfg.clip_max);
        Self {
            gene,
            mean,
            sample_variance,
            standard_deviation: sample_variance.sqrt(),
            offset,
            multiplier,
            implicit_zero,
        }
    }

    #[inline]
    fn transform(self, x: f64, bound: Option<f64>) -> f64 {
        clip((x + self.offset) * self.multiplier, bound)
    }
}

#[inline]
fn clip(x: f64, bound: Option<f64>) -> f64 {
    bound.map_or(x, |upper| x.min(upper))
}

/// Borrows the source CSC. Columns are in the supplied feature order and rows
/// remain in source cell order.
pub struct ScaledExpression<'a> {
    matrix: &'a Matrix,
    gene_map: Vec<usize>,
    parameters: Vec<ScalingParameters>,
    clip_max: Option<f64>,
    sum_squares: f64,
}

fn selection(matrix: &Matrix, genes: &[usize]) -> Result<Vec<usize>> {
    let mut map = vec![usize::MAX; matrix.n_genes()];
    for (column, &gene) in genes.iter().enumerate() {
        let slot = map
            .get_mut(gene)
            .ok_or_else(|| Error::invalid("scaling gene index is out of range"))?;
        if *slot != usize::MAX {
            return Err(Error::invalid("scaling gene indices must be unique"));
        }
        *slot = column;
    }
    Ok(map)
}

impl<'a> ScaledExpression<'a> {
    pub fn new(matrix: &'a Matrix, genes: &[usize], config: ScalingConfig) -> Result<Self> {
        config.validate()?;
        let gene_map = selection(matrix, genes)?;
        let mut moments = vec![Moments::default(); genes.len()];
        for (&gene, &value) in matrix.row_idx().iter().zip(matrix.values()) {
            let index = gene_map[gene as usize];
            if index != usize::MAX {
                if !value.is_finite() {
                    return Err(Error::invalid(
                        "scaling input contains non-finite expression",
                    ));
                }
                moments[index].push(f64::from(value));
            }
        }
        let parameters: Vec<_> = genes
            .iter()
            .zip(&moments)
            .map(|(&gene, &nonzero)| {
                ScalingParameters::from_moments(
                    gene,
                    nonzero.with_zeros(matrix.n_cells()).expect("canonical CSC"),
                    config,
                )
            })
            .collect();
        let sum_squares = if config.center && !config.scale && config.clip_max.is_none() {
            // Preserve the legacy PCA normalization and reduction order.
            moments
                .into_iter()
                .map(|m| {
                    m.with_zeros(matrix.n_cells())
                        .expect("canonical CSC")
                        .population_variance()
                        .unwrap_or_default()
                        * matrix.n_cells() as f64
                })
                .sum()
        } else {
            let mut norm: Vec<_> = moments
                .iter()
                .zip(&parameters)
                .map(|(m, p)| (matrix.n_cells() - m.count()) as f64 * p.implicit_zero.powi(2))
                .collect();
            for (&gene, &value) in matrix.row_idx().iter().zip(matrix.values()) {
                let index = gene_map[gene as usize];
                if index != usize::MAX {
                    norm[index] += parameters[index]
                        .transform(f64::from(value), config.clip_max)
                        .powi(2);
                }
            }
            norm.into_iter().sum()
        };
        Ok(Self {
            matrix,
            gene_map,
            parameters,
            clip_max: config.clip_max,
            sum_squares,
        })
    }

    pub fn parameters(&self) -> &[ScalingParameters] {
        &self.parameters
    }

    #[inline]
    fn cell_values(&self, cell: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let range = cell_range(self.matrix, cell);
        self.matrix.row_idx()[range.clone()]
            .iter()
            .zip(&self.matrix.values()[range])
            .filter_map(|(&gene, &value)| {
                let index = self.gene_map[gene as usize];
                if index == usize::MAX {
                    return None;
                }
                let transform = self.parameters[index];
                let value = f64::from(value);
                let delta = if self.clip_max.is_none() {
                    value * transform.multiplier
                } else {
                    transform.transform(value, self.clip_max) - transform.implicit_zero
                };
                Some((index, delta))
            })
    }

    /// Extract the requested column from the operator without densifying the others.
    pub fn feature(&self, column: usize, memory_budget_bytes: usize) -> Result<Vec<f64>> {
        if column >= self.ncols() {
            return Err(Error::invalid("scaling feature index is out of range"));
        }
        checked_bytes(self.nrows(), 1, 1, memory_budget_bytes, "scaled feature")?;
        let p = self.parameters[column];
        let mut output = vec![p.implicit_zero; self.nrows()];
        for (cell, value) in output.iter_mut().enumerate() {
            let range = cell_range(self.matrix, cell);
            if let Ok(idx) = self.matrix.row_idx()[range.clone()].binary_search(&(p.gene as u32)) {
                *value = p.transform(
                    f64::from(self.matrix.values()[range.start + idx]),
                    self.clip_max,
                );
            }
        }
        Ok(output)
    }
}

impl LinearOperator for ScaledExpression<'_> {
    fn nrows(&self) -> usize {
        self.matrix.n_cells()
    }
    fn ncols(&self) -> usize {
        self.parameters.len()
    }

    fn multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        check_product(rhs, self.ncols(), self.nrows())?;
        if rhs.ncols() < kernels::SKETCH_BLOCK {
            return Ok(kernels::project_columns(
                self.nrows(),
                rhs,
                par,
                |weights, out| {
                    let shift = self
                        .parameters
                        .iter()
                        .zip(weights)
                        .map(|(p, w)| p.implicit_zero * w)
                        .sum::<f64>();
                    for (cell, value) in out.iter_mut().enumerate() {
                        *value = self
                            .cell_values(cell)
                            .fold(shift, |sum, (gene, delta)| sum + delta * weights[gene]);
                    }
                },
            ));
        }
        Ok(kernels::project_blocks(
            self.nrows(),
            rhs.ncols(),
            par,
            |start, output| {
                let source = kernels::block_columns(rhs, start, output.len());
                let weights: Vec<_> = (0..self.ncols())
                    .map(|gene| source.map(|column| column[gene]))
                    .collect();
                let mut shifts = [0.0; kernels::SKETCH_BLOCK];
                for (p, weights) in self.parameters.iter().zip(&weights) {
                    for (shift, &weight) in shifts.iter_mut().zip(weights) {
                        *shift += p.implicit_zero * weight;
                    }
                }
                for cell in 0..self.nrows() {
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
            },
        ))
    }

    fn transpose_multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        check_product(rhs, self.nrows(), self.ncols())?;
        if rhs.ncols() < kernels::SKETCH_BLOCK {
            return Ok(kernels::project_columns(
                self.ncols(),
                rhs,
                par,
                |weights, out| {
                    let sum: f64 = weights.iter().sum();
                    for (value, p) in out.iter_mut().zip(&self.parameters) {
                        *value = p.implicit_zero * sum;
                    }
                    for (cell, &weight) in weights.iter().enumerate() {
                        for (gene, delta) in self.cell_values(cell) {
                            out[gene] += delta * weight;
                        }
                    }
                },
            ));
        }
        Ok(kernels::project_blocks(
            self.ncols(),
            rhs.ncols(),
            par,
            |start, output| {
                let weights = kernels::block_columns(rhs, start, output.len());
                let sums = weights.map(|column| column.iter().copied().sum::<f64>());
                let mut projected: Vec<_> = self
                    .parameters
                    .iter()
                    .map(|p| sums.map(|sum| p.implicit_zero * sum))
                    .collect();
                for cell in 0..self.nrows() {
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
            },
        ))
    }

    fn block(&self, rows: Range<usize>, cols: Range<usize>, budget: usize) -> Result<Mat<f64>> {
        check_block(self, &rows, &cols, budget)?;
        let mut result = Mat::from_fn(rows.len(), cols.len(), |_, c| {
            self.parameters[cols.start + c].implicit_zero
        });
        for (i, cell) in rows.enumerate() {
            for entry in cell_range(self.matrix, cell) {
                let c = self.gene_map[self.matrix.row_idx()[entry] as usize];
                if cols.contains(&c) {
                    result[(i, c - cols.start)] = self.parameters[c]
                        .transform(f64::from(self.matrix.values()[entry]), self.clip_max);
                }
            }
        }
        Ok(result)
    }

    fn sum_squares(&self) -> f64 {
        self.sum_squares
    }
}

pub(crate) fn checked_bytes(
    rows: usize,
    cols: usize,
    copies: usize,
    budget: usize,
    stage: &str,
) -> Result<()> {
    rows.checked_mul(cols)
        .and_then(|n| n.checked_mul(size_of::<f64>()))
        .and_then(|n| n.checked_mul(copies))
        .filter(|&bytes| bytes <= budget.min(isize::MAX as usize))
        .ok_or_else(|| Error::invalid(format!("{stage} dimensions exceed the memory budget")))?;
    Ok(())
}

fn check_block(
    op: &impl LinearOperator,
    rows: &Range<usize>,
    cols: &Range<usize>,
    budget: usize,
) -> Result<()> {
    if rows.start > rows.end
        || cols.start > cols.end
        || rows.end > op.nrows()
        || cols.end > op.ncols()
    {
        return Err(Error::invalid("linear operator block is out of bounds"));
    }
    // Owned faer columns may be aligned with padded strides.
    let stride = rows
        .len()
        .checked_add(15)
        .ok_or_else(|| Error::invalid("operator block row count overflow"))?
        & !15;
    checked_bytes(stride, cols.len(), 1, budget, "operator block")
}

fn check_product(rhs: &Mat<f64>, input_rows: usize, output_rows: usize) -> Result<()> {
    if rhs.nrows() != input_rows {
        return Err(Error::invalid(
            "linear operator product dimensions do not align",
        ));
    }
    let stride = output_rows
        .checked_add(15)
        .ok_or_else(|| Error::invalid("operator output row count overflow"))?
        & !15;
    checked_bytes(stride, rhs.ncols(), 1, usize::MAX, "operator product")
}
