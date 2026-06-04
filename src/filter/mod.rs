use kira_scio::SoaCscMatrix;

use crate::error::{Error, Result};
use crate::qc::{CellQC, GeneQC};
use crate::types::{Cell, Dataset, Gene};

#[derive(Debug, Clone, Copy)]
pub struct FilterConfig {
    pub min_genes_per_cell: u32,
    pub max_pct_mt: f32,
    pub min_cells_per_gene: u32,
}

pub fn build_cell_mask(cell_qc: &CellQC, cfg: &FilterConfig) -> Vec<bool> {
    cell_qc
        .n_genes
        .iter()
        .zip(cell_qc.pct_mt.iter())
        .map(|(&n, &pct)| n >= cfg.min_genes_per_cell && pct <= cfg.max_pct_mt)
        .collect()
}

pub fn build_gene_mask(gene_qc: &GeneQC, cfg: &FilterConfig) -> Vec<bool> {
    gene_qc
        .n_cells
        .iter()
        .map(|&n| n >= cfg.min_cells_per_gene)
        .collect()
}

/// Prefix-sum index map. `u32::MAX` sentinel when `keep[i] == false`.
pub fn build_index_map(keep: &[bool]) -> (Vec<u32>, usize) {
    let mut map = vec![u32::MAX; keep.len()];
    let mut next: u32 = 0;
    for (i, &k) in keep.iter().enumerate() {
        if k {
            map[i] = next;
            next += 1;
        }
    }
    (map, next as usize)
}

pub fn filter_dataset(
    dataset: Dataset,
    keep_gene: &[bool],
    keep_cell: &[bool],
    gene_map: &[u32],
    cell_map: &[u32],
    new_n_genes: usize,
    new_n_cells: usize,
) -> Result<Dataset> {
    if keep_gene.len() != dataset.genes.len() {
        return Err(Error::invalid("keep_gene length mismatch"));
    }
    if keep_cell.len() != dataset.cells.len() {
        return Err(Error::invalid("keep_cell length mismatch"));
    }

    let matrix = filter_csc(
        &dataset.matrix,
        keep_gene,
        keep_cell,
        gene_map,
        cell_map,
        new_n_genes,
        new_n_cells,
    )?;

    let genes: Vec<Gene> = dataset
        .genes
        .into_iter()
        .zip(keep_gene.iter())
        .filter_map(|(g, &k)| k.then_some(g))
        .collect();
    let cells: Vec<Cell> = dataset
        .cells
        .into_iter()
        .zip(keep_cell.iter())
        .filter_map(|(c, &k)| k.then_some(c))
        .collect();

    Ok(Dataset {
        matrix,
        genes,
        cells,
    })
}

fn filter_csc(
    matrix: &SoaCscMatrix,
    keep_gene: &[bool],
    keep_cell: &[bool],
    gene_map: &[u32],
    cell_map: &[u32],
    new_n_genes: usize,
    new_n_cells: usize,
) -> Result<SoaCscMatrix> {
    let col_ptr_old = &matrix.col_ptr;
    let row_idx_old = &matrix.row_idx;
    let values_old = &matrix.values;

    // Pass 1: per-new-column NNZ counts.
    let mut col_counts = vec![0usize; new_n_cells];

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        let counts: Vec<(u32, usize)> = (0..matrix.n_cells)
            .into_par_iter()
            .filter(|&c| keep_cell[c])
            .map(|c| {
                let start = col_ptr_old[c];
                let end = col_ptr_old[c + 1];
                let mut n = 0usize;
                for &r in &row_idx_old[start..end] {
                    if keep_gene[r] {
                        n += 1;
                    }
                }
                (cell_map[c], n)
            })
            .collect();
        for (new_c, n) in counts {
            col_counts[new_c as usize] = n;
        }
    }
    #[cfg(not(feature = "threads"))]
    {
        for c in 0..matrix.n_cells {
            if !keep_cell[c] {
                continue;
            }
            let start = col_ptr_old[c];
            let end = col_ptr_old[c + 1];
            let mut n = 0usize;
            for &r in &row_idx_old[start..end] {
                if keep_gene[r] {
                    n += 1;
                }
            }
            col_counts[cell_map[c] as usize] = n;
        }
    }

    let mut col_ptr_new = vec![0usize; new_n_cells + 1];
    let mut acc: usize = 0;
    for (i, &count) in col_counts.iter().enumerate() {
        acc = acc
            .checked_add(count)
            .ok_or_else(|| Error::invalid("filtered nnz overflows usize"))?;
        col_ptr_new[i + 1] = acc;
    }
    let nnz_new = acc;

    let mut row_idx_new = vec![0usize; nnz_new];
    let mut values_new = vec![0f32; nnz_new];

    // Pass 2: scatter to disjoint per-new-column windows.
    let schedule: Vec<(u32, usize)> = (0..matrix.n_cells)
        .filter(|&c| keep_cell[c])
        .map(|c| (c as u32, col_ptr_new[cell_map[c] as usize]))
        .collect();

    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        // SAFETY: per-new-column write windows are disjoint by the prefix-sum
        // construction of col_ptr_new, so concurrent writes don't alias.
        let row_ptr = row_idx_new.as_mut_ptr() as usize;
        let val_ptr = values_new.as_mut_ptr() as usize;
        schedule.par_iter().for_each(|&(old_c, write_at)| {
            let old_c = old_c as usize;
            let start = col_ptr_old[old_c];
            let end = col_ptr_old[old_c + 1];
            let row_ptr = row_ptr as *mut usize;
            let val_ptr = val_ptr as *mut f32;
            let mut cursor = 0usize;
            for i in start..end {
                let r = row_idx_old[i];
                if !keep_gene[r] {
                    continue;
                }
                let new_r = gene_map[r] as usize;
                unsafe {
                    *row_ptr.add(write_at + cursor) = new_r;
                    *val_ptr.add(write_at + cursor) = values_old[i];
                }
                cursor += 1;
            }
        });
    }
    #[cfg(not(feature = "threads"))]
    {
        for &(old_c, write_at) in &schedule {
            let old_c = old_c as usize;
            let start = col_ptr_old[old_c];
            let end = col_ptr_old[old_c + 1];
            let mut cursor = write_at;
            for i in start..end {
                let r = row_idx_old[i];
                if !keep_gene[r] {
                    continue;
                }
                row_idx_new[cursor] = gene_map[r] as usize;
                values_new[cursor] = values_old[i];
                cursor += 1;
            }
        }
    }

    let filtered = SoaCscMatrix {
        n_cells: new_n_cells,
        n_genes: new_n_genes,
        col_ptr: col_ptr_new,
        row_idx: row_idx_new,
        values: values_new,
    };
    debug_assert!(filtered.validate().is_ok(), "filter produced invalid CSC");
    Ok(filtered)
}
