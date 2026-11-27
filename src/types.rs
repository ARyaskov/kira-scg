use std::sync::Arc;

use kira_scio::SoaCscMatrix;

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

#[derive(Debug)]
pub struct Dataset {
    matrix: SoaCscMatrix,
    integer_counts: Option<Vec<u64>>,
    genes: Vec<Gene>,
    cells: Vec<Cell>,
}

impl Dataset {
    pub fn new(matrix: SoaCscMatrix, genes: Vec<Gene>, cells: Vec<Cell>) -> Result<Self> {
        if genes.len() != matrix.n_genes || cells.len() != matrix.n_cells {
            return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
        }
        let mut matrix = matrix;
        if matrix
            .values
            .iter()
            .any(|&value| !value.is_finite() || value < 0.0)
        {
            return Err(Error::invalid("CSC counts must be finite and non-negative"));
        }
        canonicalize_counts(
            matrix.n_cells,
            matrix.n_genes,
            &mut matrix.col_ptr,
            &mut matrix.row_idx,
            &mut matrix.values,
            |entries| {
                let sum: f64 = entries.iter().map(|&(_, value)| f64::from(value)).sum();
                let value = sum as f32;
                if !value.is_finite() {
                    return Err(Error::invalid("combined CSC count exceeds f32 range"));
                }
                Ok(value)
            },
        )?;
        Ok(Self::from_filtered(matrix, genes, cells, None))
    }

    pub(crate) fn new_integer(
        mut input: CscInput<u64>,
        genes: Vec<Gene>,
        cells: Vec<Cell>,
    ) -> Result<Self> {
        if genes.len() != input.n_genes || cells.len() != input.n_cells {
            return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
        }
        canonicalize_counts(
            input.n_cells,
            input.n_genes,
            &mut input.col_ptr,
            &mut input.row_idx,
            &mut input.values,
            |entries| {
                entries.iter().try_fold(0u64, |sum, &(_, value)| {
                    sum.checked_add(value)
                        .ok_or_else(|| Error::invalid("combined CSC count exceeds u64 range"))
                })
            },
        )?;
        let values = input.values.iter().map(|&value| value as f32).collect();
        let matrix = SoaCscMatrix {
            n_cells: input.n_cells,
            n_genes: input.n_genes,
            col_ptr: input.col_ptr,
            row_idx: input.row_idx,
            values,
        };
        Ok(Self::from_filtered(
            matrix,
            genes,
            cells,
            Some(input.values),
        ))
    }

    /// Exact source counts aligned to the matrix indices, when loaded from integer input.
    pub fn integer_counts(&self) -> Option<&[u64]> {
        self.integer_counts.as_deref()
    }

    pub(crate) fn discard_integer_counts(&mut self) {
        self.integer_counts = None;
    }

    pub fn matrix(&self) -> &SoaCscMatrix {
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

    pub(crate) fn normalization_input(&mut self) -> (&mut SoaCscMatrix, Option<&[u64]>) {
        (&mut self.matrix, self.integer_counts.as_deref())
    }

    pub(crate) fn into_parts(self) -> DatasetParts {
        DatasetParts {
            matrix: self.matrix,
            genes: self.genes,
            cells: self.cells,
            integer_counts: self.integer_counts,
        }
    }

    pub(crate) fn from_filtered(
        matrix: SoaCscMatrix,
        genes: Vec<Gene>,
        cells: Vec<Cell>,
        integer_counts: Option<Vec<u64>>,
    ) -> Self {
        Self {
            matrix,
            genes,
            cells,
            integer_counts,
        }
    }

    #[inline]
    pub fn n_cells(&self) -> usize {
        self.matrix.n_cells
    }

    #[inline]
    pub fn n_genes(&self) -> usize {
        self.matrix.n_genes
    }

    #[inline]
    pub fn nnz(&self) -> usize {
        self.matrix.values.len()
    }
}

pub(crate) struct DatasetParts {
    pub matrix: SoaCscMatrix,
    pub genes: Vec<Gene>,
    pub cells: Vec<Cell>,
    pub integer_counts: Option<Vec<u64>>,
}

pub(crate) struct CscInput<T> {
    pub n_cells: usize,
    pub n_genes: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<T>,
}

impl From<CscInput<f32>> for SoaCscMatrix {
    fn from(input: CscInput<f32>) -> Self {
        Self {
            n_cells: input.n_cells,
            n_genes: input.n_genes,
            col_ptr: input.col_ptr,
            row_idx: input.row_idx,
            values: input.values,
        }
    }
}

fn canonicalize_counts<T: Copy + Default + PartialEq>(
    n_cells: usize,
    n_genes: usize,
    col_ptr: &mut [usize],
    row_idx: &mut Vec<usize>,
    values: &mut Vec<T>,
    combine: impl Fn(&[(usize, T)]) -> Result<T>,
) -> Result<()> {
    let nnz = values.len();
    if n_cells.checked_add(1) != Some(col_ptr.len())
        || col_ptr.first() != Some(&0)
        || col_ptr.last() != Some(&nnz)
        || col_ptr.windows(2).any(|range| range[0] > range[1])
        || row_idx.len() != nnz
    {
        return Err(Error::invalid("invalid CSC structure"));
    }
    if row_idx.iter().any(|&row| row >= n_genes) {
        return Err(Error::invalid("CSC gene index is out of bounds"));
    }
    let zero = T::default();
    if !values.contains(&zero)
        && col_ptr
            .windows(2)
            .all(|range| row_idx[range[0]..range[1]].is_sorted_by(|a, b| a < b))
    {
        return Ok(());
    }

    // Compact in place. The write cursor never advances past the current column.
    let mut entries = Vec::new();
    let mut write_at = 0;
    for col in 0..n_cells {
        let start = col_ptr[col];
        let end = col_ptr[col + 1];
        col_ptr[col] = write_at;
        entries.clear();
        entries.extend(
            row_idx[start..end]
                .iter()
                .copied()
                .zip(values[start..end].iter().copied())
                .filter(|(_, value)| *value != zero),
        );
        entries.sort_by_key(|&(row, _)| row);
        for same_gene in entries.chunk_by(|a, b| a.0 == b.0) {
            row_idx[write_at] = same_gene[0].0;
            values[write_at] = if same_gene.len() == 1 {
                same_gene[0].1
            } else {
                combine(same_gene)?
            };
            write_at += 1;
        }
    }
    col_ptr[n_cells] = write_at;
    row_idx.truncate(write_at);
    values.truncate(write_at);
    Ok(())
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
