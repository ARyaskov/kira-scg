//! Reusable SVD projection for cell-aligned ordinary least squares.

use std::{
    collections::{BTreeSet, HashSet},
    ops::Range,
};

use faer::{
    Accum, Mat, Par,
    linalg::{matmul::matmul, solvers::Svd},
};
use serde::{Deserialize, Serialize};

use super::{
    ScaledExpression, ScalingConfig, ScalingParameters, check_block, check_product, checked_bytes,
    clip, selection,
};
use crate::pca::{LinearOperator, operator::parallelism};
use crate::stats::{Moments, cell_range};
use crate::{Error, Matrix, Result};

pub enum Covariate<'a> {
    Numeric {
        name: &'a str,
        values: &'a [f64],
    },
    /// Nonnegative categorical codes, with -1 reserved for missing.
    Categorical {
        name: &'a str,
        codes: &'a [i32],
    },
}

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MissingCovariates {
    #[default]
    Error,
    DropCovariate,
    /// Use the observed mean for numeric values and a separate category for missing codes.
    Impute,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
pub struct RegressionConfig {
    pub intercept: bool,
    pub standardize_numeric: bool,
    pub missing: MissingCovariates,
    pub memory_budget_bytes: usize,
}

impl Default for RegressionConfig {
    fn default() -> Self {
        Self {
            intercept: true,
            standardize_numeric: false,
            missing: MissingCovariates::Error,
            memory_budget_bytes: 256 << 20,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct RegressionResult {
    pub effective_rank: usize,
    pub rank_tolerance: f64,
    pub encoded_columns: Vec<String>,
    pub excluded_covariates: Vec<String>,
    pub residual_sample_variance: Vec<f64>,
}

enum DesignColumn<'a> {
    Intercept,
    Numeric {
        input: &'a [f64],
        imputed: f64,
        center: f64,
        divisor: f64,
    },
    Category {
        codes: &'a [i32],
        level: i32,
    },
}

impl DesignColumn<'_> {
    fn value(&self, row: usize) -> f64 {
        match *self {
            Self::Intercept => 1.0,
            Self::Numeric {
                input,
                imputed,
                center,
                divisor,
            } => {
                let value = if input[row].is_finite() {
                    input[row]
                } else {
                    imputed
                };
                (value - center) / divisor
            }
            Self::Category { codes, level } => (codes[row] == level) as u8 as f64,
        }
    }
}

fn design<'a>(
    rows: usize,
    covariates: &'a [Covariate<'a>],
    config: RegressionConfig,
) -> Result<(Vec<DesignColumn<'a>>, Vec<String>, Vec<String>)> {
    let mut columns = Vec::new();
    let mut names = Vec::new();
    let mut excluded = Vec::new();
    let mut seen = HashSet::new();
    if config.intercept {
        columns.push(DesignColumn::Intercept);
        names.push("(Intercept)".to_owned());
    }
    for input in covariates {
        let (name, len, missing) = match input {
            Covariate::Numeric { name, values } => {
                (*name, values.len(), values.iter().any(|x| !x.is_finite()))
            }
            Covariate::Categorical { name, codes } => {
                if codes.iter().any(|&x| x < -1) {
                    return Err(Error::invalid(format!(
                        "invalid categorical code for {name}"
                    )));
                }
                (*name, codes.len(), codes.contains(&-1))
            }
        };
        if name.is_empty() || !seen.insert(name) || len != rows {
            return Err(Error::invalid(format!(
                "invalid name, duplicate or misaligned covariate {name:?}"
            )));
        }
        if missing {
            match config.missing {
                MissingCovariates::Error => {
                    return Err(Error::invalid(format!(
                        "missing value in covariate {name:?}"
                    )));
                }
                MissingCovariates::DropCovariate => {
                    excluded.push(name.to_owned());
                    continue;
                }
                MissingCovariates::Impute => {}
            }
        }

        match input {
            Covariate::Numeric { values, .. } => {
                let mut observed = Moments::default();
                for &v in values.iter().filter(|v| v.is_finite()) {
                    observed.push(v);
                }
                let Some(imputed) = observed.mean() else {
                    excluded.push(name.to_owned());
                    continue;
                };
                if !imputed.is_finite()
                    || observed.sample_variance().is_some_and(|v| !v.is_finite())
                {
                    return Err(Error::invalid(format!(
                        "numeric covariate {name:?} overflows stable moments"
                    )));
                }
                let (center, divisor) = if config.standardize_numeric {
                    let sd = if rows > 1 {
                        (observed.population_variance().unwrap_or(0.0)
                            * (observed.count() as f64 / (rows - 1) as f64))
                            .sqrt()
                    } else {
                        0.0
                    };
                    (
                        if config.intercept { imputed } else { 0.0 },
                        if sd > 0.0 { sd } else { 1.0 },
                    )
                } else {
                    (0.0, 1.0)
                };
                columns.push(DesignColumn::Numeric {
                    input: values,
                    imputed,
                    center,
                    divisor,
                });
                names.push(name.to_owned());
            }
            Covariate::Categorical { codes, .. } => {
                let levels: BTreeSet<_> = codes.iter().copied().collect();
                // Omit one reference when an intercept is in the design.
                let mut levels = levels.into_iter();
                if config.intercept {
                    levels.next();
                }
                let initial = columns.len();
                for level in levels {
                    columns.push(DesignColumn::Category { codes, level });
                    names.push(format!("{name}={level}"));
                }
                if columns.len() == initial {
                    excluded.push(name.to_owned());
                }
            }
        }
    }
    Ok((columns, names, excluded))
}

/// Exact residual expression reconstructed from the original sparse matrix
/// and an orthonormal basis of the covariate design.
pub struct RegressedExpression<'a> {
    base: ScaledExpression<'a>,
    basis: Mat<f64>,
    coefficients: Mat<f64>,
    config: ScalingConfig,
    diagnostics: RegressionResult,
    sum_squares: f64,
}

impl<'a> RegressedExpression<'a> {
    pub fn new(
        matrix: &'a Matrix,
        genes: &[usize],
        covariates: &[Covariate<'_>],
        scaling: ScalingConfig,
        config: RegressionConfig,
    ) -> Result<Self> {
        scaling.validate()?;
        let rows = matrix.n_cells();
        if rows == 0 {
            return Err(Error::invalid("regression requires at least one cell"));
        }
        let (columns, names, excluded) = design(rows, covariates, config)?;
        let max_rank = rows.min(columns.len());
        // Include the design and SVD work buffers, plus the basis, coefficients, and scratch.
        let width = columns
            .len()
            .max(genes.len())
            .checked_add(15)
            .ok_or_else(|| Error::invalid("regression width overflow"))?
            & !15;
        let height = rows
            .max(width)
            .checked_add(15)
            .ok_or_else(|| Error::invalid("regression height overflow"))?
            & !15;
        checked_bytes(
            height,
            columns.len().max(max_rank).max(1),
            8,
            config.memory_budget_bytes,
            "regression workspace",
        )?;
        let (basis, rank_tolerance) = if columns.is_empty() {
            (Mat::zeros(rows, 0), 0.0)
        } else {
            let design = Mat::from_fn(rows, columns.len(), |row, col| columns[col].value(row));
            if design
                .col_iter()
                .any(|column| column.iter().any(|&x| !x.is_finite()))
            {
                return Err(Error::invalid(
                    "regression design contains non-finite transformed entries",
                ));
            }
            let svd = Svd::new_thin(design.as_ref())
                .map_err(|e| Error::linalg("regression:svd", format!("{e:?}")))?;
            let tol = f64::EPSILON * rows.max(columns.len()) as f64 * svd.S()[0];
            let rank = (0..max_rank).take_while(|&i| svd.S()[i] > tol).count();
            (svd.U().subcols(0, rank).to_owned(), tol)
        };

        let selection = selection(matrix, genes)?;
        let raw = ScaledExpression::new(
            matrix,
            genes,
            ScalingConfig {
                scale: false,
                center: false,
                clip_max: None,
            },
        )?;
        let coefficients = raw.transpose_multiply(&basis, parallelism())?;
        let diagnostics = RegressionResult {
            effective_rank: basis.ncols(),
            rank_tolerance,
            encoded_columns: names,
            excluded_covariates: excluded,
            residual_sample_variance: Vec::new(),
        };
        let mut result = Self {
            base: raw,
            basis,
            coefficients,
            config: scaling,
            diagnostics,
            sum_squares: 0.0,
        };
        let mut moments = vec![Moments::default(); genes.len()];
        let mut raw_magnitude = vec![0.0f64; genes.len()];
        for (&index, &value) in matrix.row_idx().iter().zip(matrix.values()) {
            let selected = selection[index as usize];
            if selected != usize::MAX {
                raw_magnitude[selected] = raw_magnitude[selected].max(f64::from(value).abs());
            }
        }
        let mut residuals = vec![0.0; genes.len()];
        for row in 0..rows {
            result.residual_row(row, &mut residuals);
            for (m, &value) in moments.iter_mut().zip(&residuals) {
                m.push(value);
            }
        }
        let parameters: Vec<_> = genes
            .iter()
            .zip(moments)
            .zip(raw_magnitude)
            .map(|((&gene, m), magnitude)| {
                let mut parameter = ScalingParameters::from_moments(gene, m, scaling);
                let tolerance = magnitude * (8.0 * f64::EPSILON) * rows.max(columns.len()) as f64;
                if scaling.scale
                    && parameter.standard_deviation <= tolerance
                    && (scaling.center || parameter.mean.abs() <= tolerance)
                {
                    parameter.multiplier = 0.0;
                    parameter.implicit_zero = clip(0.0, scaling.clip_max);
                }
                parameter
            })
            .collect();
        result.diagnostics.residual_sample_variance =
            parameters.iter().map(|p| p.sample_variance).collect();
        result.base.parameters = parameters;

        for row in 0..rows {
            result.scaled_row(row, &mut residuals);
            result.sum_squares += residuals.iter().map(|v| v * v).sum::<f64>();
        }
        Ok(result)
    }

    pub fn parameters(&self) -> &[ScalingParameters] {
        self.base.parameters()
    }
    pub fn diagnostics(&self) -> &RegressionResult {
        &self.diagnostics
    }

    fn residual_row(&self, row: usize, output: &mut [f64]) {
        output.fill(0.0);
        for component in 0..self.basis.ncols() {
            let weight = self.basis[(row, component)];
            for (out, &coef) in output
                .iter_mut()
                .zip(self.coefficients.col_as_slice(component))
            {
                *out -= weight * coef;
            }
        }
        for entry in cell_range(self.base.matrix, row) {
            let col = self.base.gene_map[self.base.matrix.row_idx()[entry] as usize];
            if col != usize::MAX {
                output[col] += f64::from(self.base.matrix.values()[entry]);
            }
        }
    }

    fn scaled_row(&self, row: usize, output: &mut [f64]) {
        self.residual_row(row, output);
        for (value, p) in output.iter_mut().zip(self.parameters()) {
            *value = p.transform(*value, self.config.clip_max);
        }
    }

    fn linear_base(&self, rhs: &Mat<f64>, par: Par, transpose: bool) -> Result<Mat<f64>> {
        if transpose {
            self.base.transpose_multiply(rhs, par)
        } else {
            self.base.multiply(rhs, par)
        }
    }
}

impl LinearOperator for RegressedExpression<'_> {
    fn nrows(&self) -> usize {
        self.base.nrows()
    }
    fn ncols(&self) -> usize {
        self.base.ncols()
    }

    fn multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        check_product(rhs, self.ncols(), self.nrows())?;
        if self.config.clip_max.is_none() {
            let mut output = self.linear_base(rhs, par, false)?;
            if self.basis.ncols() == 0 {
                return Ok(output);
            }
            let weighted = Mat::from_fn(rhs.nrows(), rhs.ncols(), |row, col| {
                self.parameters()[row].multiplier * rhs[(row, col)]
            });
            let mut coefficients = Mat::zeros(self.basis.ncols(), rhs.ncols());
            matmul(
                coefficients.as_mut(),
                Accum::Replace,
                self.coefficients.transpose(),
                &weighted,
                1.0,
                par,
            );
            matmul(
                output.as_mut(),
                Accum::Add,
                &self.basis,
                &coefficients,
                -1.0,
                par,
            );
            return Ok(output);
        }
        let mut output = Mat::zeros(self.nrows(), rhs.ncols());
        let mut residuals = vec![0.0; self.ncols()];
        for row in 0..self.nrows() {
            self.scaled_row(row, &mut residuals);
            for col in 0..rhs.ncols() {
                output[(row, col)] = residuals
                    .iter()
                    .zip(rhs.col_as_slice(col))
                    .map(|(x, y)| x * y)
                    .sum();
            }
        }
        Ok(output)
    }

    fn transpose_multiply(&self, rhs: &Mat<f64>, par: Par) -> Result<Mat<f64>> {
        check_product(rhs, self.nrows(), self.ncols())?;
        if self.config.clip_max.is_none() {
            let mut output = self.linear_base(rhs, par, true)?;
            if self.basis.ncols() == 0 {
                return Ok(output);
            }
            let mut projected = Mat::zeros(self.basis.ncols(), rhs.ncols());
            matmul(
                projected.as_mut(),
                Accum::Replace,
                self.basis.transpose(),
                rhs,
                1.0,
                par,
            );
            let mut fit = Mat::zeros(self.ncols(), rhs.ncols());
            matmul(
                fit.as_mut(),
                Accum::Replace,
                &self.coefficients,
                &projected,
                1.0,
                par,
            );
            for col in 0..rhs.ncols() {
                for row in 0..self.ncols() {
                    output[(row, col)] -= self.parameters()[row].multiplier * fit[(row, col)];
                }
            }
            return Ok(output);
        }
        let mut output = Mat::zeros(self.ncols(), rhs.ncols());
        let mut residuals = vec![0.0; self.ncols()];
        for row in 0..self.nrows() {
            self.scaled_row(row, &mut residuals);
            for col in 0..rhs.ncols() {
                for (out, value) in output.col_as_slice_mut(col).iter_mut().zip(&residuals) {
                    *out += rhs[(row, col)] * value;
                }
            }
        }
        Ok(output)
    }

    fn block(
        &self,
        rows: Range<usize>,
        cols: Range<usize>,
        memory_budget_bytes: usize,
    ) -> Result<Mat<f64>> {
        let scratch = self
            .ncols()
            .checked_mul(size_of::<f64>())
            .and_then(|bytes| memory_budget_bytes.checked_sub(bytes))
            .ok_or_else(|| Error::invalid("regression block scratch exceeds the memory budget"))?;
        check_block(self, &rows, &cols, scratch)?;
        let mut output = Mat::zeros(rows.len(), cols.len());
        let mut residuals = vec![0.0; self.ncols()];
        for (local, row) in rows.enumerate() {
            self.scaled_row(row, &mut residuals);
            for (col, &value) in residuals[cols.clone()].iter().enumerate() {
                output[(local, col)] = value;
            }
        }
        Ok(output)
    }

    fn sum_squares(&self) -> f64 {
        self.sum_squares
    }
}
