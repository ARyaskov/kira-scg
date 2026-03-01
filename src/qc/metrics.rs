use crate::error::{Error, Result};
use crate::sparse::SparseCSC;
use crate::types::Gene;

pub struct CellQC {
    pub n_counts: Vec<f32>,
    pub n_genes: Vec<u32>,
    pub pct_mt: Vec<f32>,
}

pub struct GeneQC {
    pub n_cells: Vec<u32>,
}

pub fn compute_cell_qc(matrix: &SparseCSC, genes: &[Gene]) -> Result<CellQC> {
    if matrix.n_rows != genes.len() {
        return Err(Error::invalid("gene metadata length mismatch"));
    }
    let n_cols = matrix.n_cols;
    let mito_flags: Vec<bool> = genes.iter().map(|g| g.is_mito).collect();

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        let col_ptr = &matrix.col_ptr;
        let row_idx = &matrix.row_idx;
        let values = &matrix.values;
        let results: Vec<(f32, u32, f32)> = (0..n_cols)
            .into_par_iter()
            .map(|c| {
                let start = col_ptr[c] as usize;
                let end = col_ptr[c + 1] as usize;
                let mut sum = 0f32;
                let mut mt_sum = 0f32;
                for i in start..end {
                    let v = values[i];
                    sum += v;
                    let r = row_idx[i] as usize;
                    if mito_flags[r] {
                        mt_sum += v;
                    }
                }
                let n_genes = (end - start) as u32;
                let pct_mt = if sum > 0.0 { mt_sum / sum } else { 0.0 };
                (sum, n_genes, pct_mt)
            })
            .collect();

        let mut n_counts = vec![0f32; n_cols];
        let mut n_genes = vec![0u32; n_cols];
        let mut pct_mt = vec![0f32; n_cols];
        for (i, (sum, genes, pct)) in results.into_iter().enumerate() {
            n_counts[i] = sum;
            n_genes[i] = genes;
            pct_mt[i] = pct;
        }

        return Ok(CellQC {
            n_counts,
            n_genes,
            pct_mt,
        });
    }

    #[cfg(not(feature = "threads"))]
    {
        let col_ptr = &matrix.col_ptr;
        let row_idx = &matrix.row_idx;
        let values = &matrix.values;
        let mut n_counts = vec![0f32; n_cols];
        let mut n_genes = vec![0u32; n_cols];
        let mut pct_mt = vec![0f32; n_cols];

        for c in 0..n_cols {
            let start = col_ptr[c] as usize;
            let end = col_ptr[c + 1] as usize;
            let mut sum = 0f32;
            let mut mt_sum = 0f32;
            for i in start..end {
                let v = values[i];
                sum += v;
                let r = row_idx[i] as usize;
                if mito_flags[r] {
                    mt_sum += v;
                }
            }
            n_counts[c] = sum;
            n_genes[c] = (end - start) as u32;
            pct_mt[c] = if sum > 0.0 { mt_sum / sum } else { 0.0 };
        }

        Ok(CellQC {
            n_counts,
            n_genes,
            pct_mt,
        })
    }
}

pub fn compute_gene_qc(matrix: &SparseCSC) -> Result<GeneQC> {
    let n_rows = matrix.n_rows;
    if n_rows > u32::MAX as usize {
        return Err(Error::invalid("n_rows exceeds u32::MAX"));
    }
    let mut n_cells = vec![0u32; n_rows];
    let col_ptr = &matrix.col_ptr;
    let row_idx = &matrix.row_idx;

    for c in 0..matrix.n_cols {
        let start = col_ptr[c] as usize;
        let end = col_ptr[c + 1] as usize;
        for &r in &row_idx[start..end] {
            let idx = r as usize;
            n_cells[idx] = n_cells[idx].saturating_add(1);
        }
    }

    Ok(GeneQC { n_cells })
}
