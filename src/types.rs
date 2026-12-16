use std::path::Path;
use std::sync::Arc;

use crate::Matrix;
use serde::{Deserialize, Serialize};

use crate::metadata::{self, CellMetadata, ImportOptions, MatchReport};
use crate::{Error, Result};

#[derive(Debug, Clone)]
pub struct Gene {
    pub id: Arc<str>,
    pub name: Arc<str>,
    pub kind: Option<Arc<str>>,
    pub is_mito: bool,
}

pub const RNA_FEATURE_TYPE: &str = "Gene Expression";

impl Gene {
    pub fn feature_type(&self) -> &str {
        self.kind.as_deref().unwrap_or(RNA_FEATURE_TYPE)
    }

    pub fn is_rna(&self) -> bool {
        self.feature_type() == RNA_FEATURE_TYPE
    }
}

#[derive(Debug, Clone)]
pub struct Cell {
    pub id: Arc<str>,
}

/// Interpretation of the active expression matrix.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ExpressionScale {
    RawIntegerCounts,
    RawRealCounts,
    LibrarySizeNormalized {
        scale_factor: Option<f64>,
    },
    Log1pNormalized {
        scale_factor: Option<f64>,
        log_base: f64,
    },
    OtherTransformed,
    Unknown,
}

impl ExpressionScale {
    /// Whether the active matrix can be used for count-based QC and normalization.
    pub fn is_raw(self) -> bool {
        matches!(self, Self::RawIntegerCounts | Self::RawRealCounts)
    }

    /// Whether the active matrix has a documented linear or log1p scale for fold changes.
    pub fn supports_fold_change(self) -> bool {
        !matches!(self, Self::Unknown | Self::OtherTransformed)
    }

    /// Whether the active matrix has a declared interpretation for marker discovery.
    pub fn supports_markers(self) -> bool {
        self != Self::Unknown
    }

    pub(crate) fn validate(self) -> Result<()> {
        let factor = match self {
            Self::LibrarySizeNormalized { scale_factor } => scale_factor,
            Self::Log1pNormalized {
                scale_factor,
                log_base,
            } => {
                if !log_base.is_finite() || log_base <= 1.0 {
                    return Err(Error::invalid("logarithm base must be finite and > 1"));
                }
                scale_factor
            }
            _ => None,
        };
        if factor.is_some_and(|factor| !factor.is_finite() || factor <= 0.0) {
            return Err(Error::invalid("scale factor must be finite and > 0"));
        }
        Ok(())
    }
}

/// Encoding of the raw count source, independent of whether values were retained.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CountProvenance {
    IntegerEncoded,
    CoercedFloat32,
    CoercedFloat64,
    RealValued,
    Unavailable,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ExpressionProvenance {
    pub scale: ExpressionScale,
    pub source_matrix: Option<String>,
    pub count_provenance: CountProvenance,
}

/// Raw values aligned to the active matrix's CSC positions.
#[derive(Clone, Copy, Debug)]
pub enum RawCounts<'a> {
    Integer(&'a [u64]),
    Real(&'a [f32]),
}

#[derive(Debug)]
pub struct Dataset {
    matrix: Matrix,
    integer_values: Option<Vec<u64>>,
    expression: ExpressionProvenance,
    cell_metadata: CellMetadata,
    feature_metadata: CellMetadata,
    genes: Vec<Gene>,
    cells: Vec<Cell>,
}

impl Dataset {
    /// Build a dataset whose floating-point matrix is declared as raw real counts.
    pub fn new(matrix: Matrix, genes: Vec<Gene>, cells: Vec<Cell>) -> Result<Self> {
        Self::new_expression(matrix, genes, cells, ExpressionScale::RawRealCounts)
    }

    /// Build a dataset with an explicit interpretation of its floating-point expression.
    pub fn new_expression(
        matrix: Matrix,
        genes: Vec<Gene>,
        cells: Vec<Cell>,
        scale: ExpressionScale,
    ) -> Result<Self> {
        scale.validate()?;
        if scale == ExpressionScale::RawIntegerCounts {
            return Err(Error::invalid(
                "raw integer counts require an exact integer buffer",
            ));
        }
        if genes.len() != matrix.n_genes() || cells.len() != matrix.n_cells() {
            return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
        }
        if scale != ExpressionScale::OtherTransformed
            && matrix.values().iter().any(|&value| value < 0.0)
        {
            return Err(Error::invalid("CSC expression must be non-negative"));
        }
        Ok(Self::from_filtered(DatasetParts {
            cell_metadata: CellMetadata::new(cells.len()),
            feature_metadata: CellMetadata::new(genes.len()),
            matrix,
            genes,
            cells,
            integer_values: None,
            expression: ExpressionProvenance {
                scale,
                source_matrix: None,
                count_provenance: if scale.is_raw() {
                    CountProvenance::RealValued
                } else {
                    CountProvenance::Unavailable
                },
            },
        }))
    }

    /// Build a dataset from exact source counts, canonicalizing and summing in u64.
    pub fn new_integer(input: CscInput<u64>, genes: Vec<Gene>, cells: Vec<Cell>) -> Result<Self> {
        Self::new_integer_expression(input, genes, cells, ExpressionScale::RawIntegerCounts)
    }

    pub(crate) fn new_integer_expression(
        input: CscInput<u64>,
        genes: Vec<Gene>,
        cells: Vec<Cell>,
        scale: ExpressionScale,
    ) -> Result<Self> {
        if genes.len() != input.n_genes || cells.len() != input.n_cells {
            return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
        }
        let mut input = input.into_checked_buffers()?;
        input.compact_columns(|entries| {
            sum_integer_counts(entries.iter().map(|&(_, value)| value))
        })?;
        Self::from_integer_csc(input, genes, cells, scale)
    }

    pub(crate) fn from_integer_csc(
        input: CscBuffers<u64>,
        genes: Vec<Gene>,
        cells: Vec<Cell>,
        scale: ExpressionScale,
    ) -> Result<Self> {
        scale.validate()?;
        if scale == ExpressionScale::RawRealCounts {
            return Err(Error::invalid(
                "integer expression requires an integer count declaration or a non-count scale",
            ));
        }
        let values = input.values.iter().map(|&value| value as f32).collect();
        let matrix = validated_csc(
            cells.len(),
            genes.len(),
            input.col_ptr,
            input.row_idx,
            values,
        )?;
        Ok(Self::from_filtered(DatasetParts {
            cell_metadata: CellMetadata::new(cells.len()),
            feature_metadata: CellMetadata::new(genes.len()),
            matrix,
            genes,
            cells,
            integer_values: Some(input.values),
            expression: ExpressionProvenance {
                scale,
                source_matrix: None,
                count_provenance: if scale.is_raw() {
                    CountProvenance::IntegerEncoded
                } else {
                    CountProvenance::Unavailable
                },
            },
        }))
    }

    /// Exact source counts aligned to the matrix indices, when loaded from integer input.
    pub fn integer_counts(&self) -> Option<&[u64]> {
        if matches!(
            self.expression.count_provenance,
            CountProvenance::IntegerEncoded
                | CountProvenance::CoercedFloat32
                | CountProvenance::CoercedFloat64
        ) {
            self.integer_values.as_deref()
        } else {
            None
        }
    }

    /// Exact integer values in the active expression matrix, regardless of count semantics.
    pub fn integer_expression(&self) -> Option<&[u64]> {
        if self.expression.scale == ExpressionScale::RawIntegerCounts
            || self.expression.count_provenance == CountProvenance::Unavailable
        {
            self.integer_values.as_deref()
        } else {
            None
        }
    }

    pub fn expression(&self) -> &ExpressionProvenance {
        &self.expression
    }

    pub(crate) fn set_source_matrix(&mut self, name: impl Into<String>) {
        self.expression.source_matrix = Some(name.into());
    }

    #[cfg(feature = "hdf5-io")]
    pub(crate) fn mark_coerced_counts(&mut self, single: bool) {
        self.expression.count_provenance = if single {
            CountProvenance::CoercedFloat32
        } else {
            CountProvenance::CoercedFloat64
        };
    }

    pub(crate) fn mark_log_normalized(&mut self, scale_factor: f32) {
        self.expression.scale = ExpressionScale::Log1pNormalized {
            scale_factor: Some(f64::from(scale_factor)),
            log_base: std::f64::consts::E,
        };
    }

    /// Return retained counts without deriving integers from rounded expression values.
    pub fn raw_counts(&self) -> Option<RawCounts<'_>> {
        if let Some(counts) = self.integer_counts() {
            Some(RawCounts::Integer(counts))
        } else if self.expression.scale == ExpressionScale::RawRealCounts {
            Some(RawCounts::Real(self.matrix.values()))
        } else {
            None
        }
    }

    /// Release retained raw counts only after transforming the active expression.
    pub fn discard_integer_counts(&mut self) {
        if !self.expression.scale.is_raw()
            && matches!(
                self.expression.count_provenance,
                CountProvenance::IntegerEncoded
                    | CountProvenance::CoercedFloat32
                    | CountProvenance::CoercedFloat64
            )
        {
            self.integer_values = None;
        }
    }

    /// Select a single modality before computing library sizes or testing families.
    pub fn select_feature_type(self, feature_type: &str) -> Result<Self> {
        let keep: Vec<_> = self
            .genes
            .iter()
            .map(|g| g.feature_type() == feature_type)
            .collect();
        if !keep.iter().any(|&v| v) {
            return Err(Error::invalid(format!(
                "input contains no {feature_type} features"
            )));
        }
        let cells = vec![true; self.n_cells()];
        crate::filter::filter_dataset(self, &keep, &cells)
    }

    pub fn compose_sample_key(&mut self, columns: &[String], name: &str) -> Result<()> {
        self.cell_metadata.composite_key(columns, name)
    }

    pub fn categorize_metadata(&mut self, names: &[String]) -> Result<()> {
        for name in names {
            self.cell_metadata.categorize(name)?;
        }
        Ok(())
    }

    pub fn matrix(&self) -> &Matrix {
        &self.matrix
    }

    pub fn genes(&self) -> &[Gene] {
        &self.genes
    }

    pub(crate) fn genes_mut(&mut self) -> &mut [Gene] {
        &mut self.genes
    }

    pub fn cells(&self) -> &[Cell] {
        &self.cells
    }

    pub fn cell_metadata(&self) -> &CellMetadata {
        &self.cell_metadata
    }

    pub fn feature_metadata(&self) -> &CellMetadata {
        &self.feature_metadata
    }

    pub(crate) fn attach_axis_metadata(
        &mut self,
        obs: CellMetadata,
        var: CellMetadata,
    ) -> Result<()> {
        self.cell_metadata.merge(obs)?;
        self.feature_metadata.merge(var)?;
        Ok(())
    }

    /// Join a CSV or TSV by barcode and reject columns already present in the dataset.
    pub fn import_cell_metadata(
        &mut self,
        path: &Path,
        options: &ImportOptions<'_>,
    ) -> Result<MatchReport> {
        let (metadata, report) = metadata::read_aligned(path, &self.cells, options)?;
        self.cell_metadata.merge(metadata)?;
        Ok(report)
    }

    pub(crate) fn normalization_input(&mut self) -> (&mut Matrix, Option<&[u64]>) {
        (&mut self.matrix, self.integer_values.as_deref())
    }

    pub(crate) fn into_parts(self) -> DatasetParts {
        DatasetParts {
            matrix: self.matrix,
            genes: self.genes,
            cells: self.cells,
            integer_values: self.integer_values,
            expression: self.expression,
            cell_metadata: self.cell_metadata,
            feature_metadata: self.feature_metadata,
        }
    }

    pub(crate) fn from_filtered(parts: DatasetParts) -> Self {
        Self {
            matrix: parts.matrix,
            genes: parts.genes,
            cells: parts.cells,
            integer_values: parts.integer_values,
            expression: parts.expression,
            cell_metadata: parts.cell_metadata,
            feature_metadata: parts.feature_metadata,
        }
    }

    #[inline]
    pub fn n_cells(&self) -> usize {
        self.matrix.n_cells()
    }

    #[inline]
    pub fn n_genes(&self) -> usize {
        self.matrix.n_genes()
    }

    #[inline]
    pub fn nnz(&self) -> usize {
        self.matrix.values().len()
    }
}

pub(crate) struct DatasetParts {
    pub matrix: Matrix,
    pub genes: Vec<Gene>,
    pub cells: Vec<Cell>,
    pub integer_values: Option<Vec<u64>>,
    pub expression: ExpressionProvenance,
    pub cell_metadata: CellMetadata,
    pub feature_metadata: CellMetadata,
}

/// Gene-by-cell CSC input buffers, validated when constructing a dataset.
pub struct CscInput<T> {
    pub n_cells: usize,
    pub n_genes: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<T>,
}

pub(crate) struct CscBuffers<T> {
    pub col_ptr: Vec<u64>,
    pub row_idx: Vec<u32>,
    pub values: Vec<T>,
}

impl<T> CscInput<T> {
    fn into_checked_buffers(self) -> Result<CscBuffers<T>> {
        Matrix::check_dims(self.n_cells, self.n_genes)
            .map_err(|error| Error::invalid(error.to_string()))?;
        let nnz = self.values.len();
        if self.col_ptr.len() != self.n_cells + 1
            || self.col_ptr.first() != Some(&0)
            || self.col_ptr.last() != Some(&nnz)
            || !self.col_ptr.is_sorted()
            || self.row_idx.len() != nnz
        {
            return Err(Error::invalid("invalid CSC structure"));
        }
        if self.row_idx.iter().any(|&row| row >= self.n_genes) {
            return Err(Error::invalid("CSC gene index is out of bounds"));
        }
        Ok(CscBuffers {
            col_ptr: self
                .col_ptr
                .into_iter()
                .map(|offset| offset as u64)
                .collect(),
            row_idx: self.row_idx.into_iter().map(|gene| gene as u32).collect(),
            values: self.values,
        })
    }
}

impl CscBuffers<f32> {
    pub(crate) fn into_matrix(self, n_cells: usize, n_genes: usize) -> Result<Matrix> {
        validated_csc(n_cells, n_genes, self.col_ptr, self.row_idx, self.values)
    }
}

impl TryFrom<CscInput<f32>> for Matrix {
    type Error = Error;

    fn try_from(input: CscInput<f32>) -> Result<Self> {
        if input
            .values
            .iter()
            .any(|&value| !value.is_finite() || value < 0.0)
        {
            return Err(Error::invalid(
                "CSC expression must be finite and non-negative",
            ));
        }
        let (n_cells, n_genes) = (input.n_cells, input.n_genes);
        let mut input = input.into_checked_buffers()?;
        input
            .compact_columns(|entries| sum_real_counts(entries.iter().map(|&(_, value)| value)))?;
        input.into_matrix(n_cells, n_genes)
    }
}

fn validated_csc(
    n_cells: usize,
    n_genes: usize,
    col_ptr: Vec<u64>,
    row_idx: Vec<u32>,
    values: Vec<f32>,
) -> Result<Matrix> {
    Matrix::try_from_csc(n_cells, n_genes, col_ptr, row_idx, values)
        .map_err(|error| Error::invalid(error.to_string()))
}

impl<T: Copy + Default + PartialEq> CscBuffers<T> {
    /// Remove zeros and combine duplicate rows after the caller checks the sparse layout.
    pub(crate) fn compact_columns(
        &mut self,
        combine: impl Fn(&[(u32, T)]) -> Result<T>,
    ) -> Result<()> {
        let Self {
            col_ptr,
            row_idx,
            values,
        } = self;
        if row_idx.len() != values.len() {
            return Err(Error::invalid("CSC indices and values differ in length"));
        }
        let zero = T::default();
        if !values.contains(&zero)
            && col_ptr.windows(2).all(|range| {
                row_idx[range[0] as usize..range[1] as usize].is_sorted_by(|a, b| a < b)
            })
        {
            return Ok(());
        }

        // The write cursor never advances past the current column.
        let mut entries = Vec::new();
        let mut write_at = 0;
        let n_cells = col_ptr.len() - 1;
        for col in 0..n_cells {
            let start = col_ptr[col] as usize;
            let end = col_ptr[col + 1] as usize;
            col_ptr[col] = write_at as u64;
            entries.clear();
            entries.extend(
                row_idx[start..end]
                    .iter()
                    .copied()
                    .zip(values[start..end].iter().copied()),
            );
            canonical_column(&mut entries, &combine, |row, value| {
                row_idx[write_at] = row;
                values[write_at] = value;
                write_at += 1;
            })?;
        }
        col_ptr[n_cells] = write_at as u64;
        row_idx.truncate(write_at);
        values.truncate(write_at);
        Ok(())
    }
}

pub(crate) fn canonical_column<I: Copy + Ord, T: Copy + Default + PartialEq>(
    entries: &mut [(I, T)],
    combine: impl Fn(&[(I, T)]) -> Result<T>,
    mut append: impl FnMut(I, T),
) -> Result<()> {
    entries.sort_by_key(|&(row, _)| row);
    for same_gene in entries.chunk_by(|a, b| a.0 == b.0) {
        let (row, first) = same_gene[0];
        let value = if same_gene.len() == 1 {
            first
        } else {
            combine(same_gene)?
        };
        if value != T::default() {
            append(row, value);
        }
    }
    Ok(())
}

pub(crate) fn sum_integer_counts(mut values: impl Iterator<Item = u64>) -> Result<u64> {
    values.try_fold(0u64, |sum, value| {
        sum.checked_add(value)
            .ok_or_else(|| Error::invalid("combined CSC count exceeds u64 range"))
    })
}

pub(crate) fn sum_real_counts(values: impl Iterator<Item = f32>) -> Result<f32> {
    let value = values.map(f64::from).sum::<f64>() as f32;
    if !value.is_finite() {
        return Err(Error::invalid("combined CSC count exceeds f32 range"));
    }
    Ok(value)
}

/// Case-insensitive prefixes flagged as mitochondrial.
/// Covers human `MT-`, mouse `mt-/Mt-`, FlyBase `mt:`, and `MT_`.
const MITO_PREFIXES: &[&[u8]] = &[b"mt-", b"mt:", b"mt_"];

#[inline]
pub fn is_mitochondrial(gene_id: &str, gene_symbol: &str) -> bool {
    has_mito_prefix(gene_id) || has_mito_prefix(gene_symbol)
}

fn has_mito_prefix(value: &str) -> bool {
    let bytes = value.as_bytes();
    MITO_PREFIXES
        .iter()
        .any(|p| bytes.len() >= p.len() && bytes[..p.len()].eq_ignore_ascii_case(p))
}
