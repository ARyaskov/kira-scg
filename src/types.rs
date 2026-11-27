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
    genes: Vec<Gene>,
    cells: Vec<Cell>,
}

impl Dataset {
    pub fn new(matrix: SoaCscMatrix, genes: Vec<Gene>, cells: Vec<Cell>) -> Result<Self> {
        if genes.len() != matrix.n_genes || cells.len() != matrix.n_cells {
            return Err(Error::invalid("CSC dimensions and metadata lengths differ"));
        }
        let matrix = canonicalize_counts(matrix)?;
        Ok(Self {
            matrix,
            genes,
            cells,
        })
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

    pub(crate) fn matrix_mut(&mut self) -> &mut SoaCscMatrix {
        &mut self.matrix
    }

    pub(crate) fn into_parts(self) -> (SoaCscMatrix, Vec<Gene>, Vec<Cell>) {
        (self.matrix, self.genes, self.cells)
    }

    pub(crate) fn from_filtered(matrix: SoaCscMatrix, genes: Vec<Gene>, cells: Vec<Cell>) -> Self {
        Self {
            matrix,
            genes,
            cells,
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

fn canonicalize_counts(mut matrix: SoaCscMatrix) -> Result<SoaCscMatrix> {
    let nnz = matrix.values.len();
    let ptr = &matrix.col_ptr;
    if matrix.n_cells.checked_add(1) != Some(ptr.len())
        || ptr.first() != Some(&0)
        || ptr.last() != Some(&nnz)
        || ptr.windows(2).any(|range| range[0] > range[1])
        || matrix.row_idx.len() != nnz
    {
        return Err(Error::invalid("invalid CSC structure"));
    }
    if matrix.row_idx.iter().any(|&row| row >= matrix.n_genes) {
        return Err(Error::invalid("CSC gene index is out of bounds"));
    }
    if matrix
        .values
        .iter()
        .any(|&value| !value.is_finite() || value < 0.0)
    {
        return Err(Error::invalid("CSC counts must be finite and non-negative"));
    }
    if !matrix.values.contains(&0.0)
        && ptr
            .windows(2)
            .all(|range| matrix.row_idx[range[0]..range[1]].is_sorted_by(|a, b| a < b))
    {
        return Ok(matrix);
    }

    // Compact in place. The write cursor never advances past the current column.
    let mut entries = Vec::new();
    let mut write_at = 0;
    for col in 0..matrix.n_cells {
        let start = matrix.col_ptr[col];
        let end = matrix.col_ptr[col + 1];
        matrix.col_ptr[col] = write_at;
        entries.clear();
        entries.extend(
            matrix.row_idx[start..end]
                .iter()
                .copied()
                .zip(matrix.values[start..end].iter().copied())
                .filter(|(_, value)| *value > 0.0),
        );
        entries.sort_by_key(|&(row, _)| row);
        for same_gene in entries.chunk_by(|a, b| a.0 == b.0) {
            let sum: f64 = same_gene.iter().map(|&(_, value)| f64::from(value)).sum();
            let value = sum as f32;
            if !value.is_finite() {
                return Err(Error::invalid("combined CSC count exceeds f32 range"));
            }
            matrix.row_idx[write_at] = same_gene[0].0;
            matrix.values[write_at] = value;
            write_at += 1;
        }
    }
    matrix.col_ptr[matrix.n_cells] = write_at;
    matrix.row_idx.truncate(write_at);
    matrix.values.truncate(write_at);
    Ok(matrix)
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
