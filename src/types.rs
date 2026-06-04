use std::sync::Arc;

use kira_scio::SoaCscMatrix;

#[derive(Debug, Clone)]
pub struct Gene {
    pub id: Arc<str>,
    pub name: Arc<str>,
    pub kind: Option<Arc<str>>,
    pub is_mito: bool,
}

#[derive(Debug, Clone)]
pub struct Cell {
    pub id: Arc<str>,
}

#[derive(Debug)]
pub struct Dataset {
    pub matrix: SoaCscMatrix,
    pub genes: Vec<Gene>,
    pub cells: Vec<Cell>,
}

impl Dataset {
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
