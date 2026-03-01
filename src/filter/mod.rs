use crate::error::{Error, Result};
use crate::qc::{CellQC, GeneQC};
use crate::sparse::SparseCSC;
use crate::types::{Cell, Dataset, Gene};

#[derive(Debug, Clone, Copy)]
pub struct FilterConfig {
    pub min_genes_per_cell: u32,
    pub max_pct_mt: f32,
    pub min_cells_per_gene: u32,
}

pub fn build_cell_mask(cell_qc: &CellQC, cfg: &FilterConfig) -> Vec<bool> {
    let n = cell_qc.n_genes.len();
    let mut keep = vec![false; n];
    for i in 0..n {
        keep[i] =
            cell_qc.n_genes[i] >= cfg.min_genes_per_cell && cell_qc.pct_mt[i] <= cfg.max_pct_mt;
    }
    keep
}

pub fn build_gene_mask(gene_qc: &GeneQC, cfg: &FilterConfig) -> Vec<bool> {
    let n = gene_qc.n_cells.len();
    let mut keep = vec![false; n];
    for i in 0..n {
        keep[i] = gene_qc.n_cells[i] >= cfg.min_cells_per_gene;
    }
    keep
}

pub fn build_index_map(keep: &[bool]) -> (Vec<i32>, usize) {
    let mut map = vec![-1i32; keep.len()];
    let mut next = 0i32;
    for (i, &k) in keep.iter().enumerate() {
        if k {
            map[i] = next;
            next += 1;
        }
    }
    (map, next as usize)
}

pub fn filter_dataset(
    dataset: &Dataset,
    keep_gene: &[bool],
    keep_cell: &[bool],
    gene_map: &[i32],
    cell_map: &[i32],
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

    let mut genes = Vec::with_capacity(new_n_genes);
    for (g, &keep) in dataset.genes.iter().zip(keep_gene.iter()) {
        if keep {
            genes.push(Gene {
                id: g.id.clone(),
                name: g.name.clone(),
                kind: g.kind.clone(),
                is_mito: g.is_mito,
            });
        }
    }

    let mut cells = Vec::with_capacity(new_n_cells);
    for (c, &keep) in dataset.cells.iter().zip(keep_cell.iter()) {
        if keep {
            cells.push(Cell { id: c.id.clone() });
        }
    }

    Ok(Dataset {
        matrix,
        genes,
        cells,
    })
}

fn filter_csc(
    matrix: &SparseCSC,
    keep_gene: &[bool],
    keep_cell: &[bool],
    gene_map: &[i32],
    cell_map: &[i32],
    new_n_genes: usize,
    new_n_cells: usize,
) -> Result<SparseCSC> {
    if new_n_genes > u32::MAX as usize || new_n_cells > u32::MAX as usize {
        return Err(Error::invalid("filtered dimensions exceed u32::MAX"));
    }

    let mut col_counts = vec![0u32; new_n_cells];
    for old_c in 0..matrix.n_cols {
        if !keep_cell[old_c] {
            continue;
        }
        let new_c = cell_map[old_c];
        if new_c < 0 {
            return Err(Error::invalid("cell_map contains -1 for kept cell"));
        }
        let new_c = new_c as usize;
        let start = matrix.col_ptr[old_c] as usize;
        let end = matrix.col_ptr[old_c + 1] as usize;
        let mut count = 0u32;
        for &r in &matrix.row_idx[start..end] {
            if keep_gene[r as usize] {
                count += 1;
            }
        }
        col_counts[new_c] = count;
    }

    let mut col_ptr = vec![0u32; new_n_cells + 1];
    let mut sum: u64 = 0;
    for (i, &count) in col_counts.iter().enumerate() {
        sum += count as u64;
        if sum > u32::MAX as u64 {
            return Err(Error::invalid("filtered nnz exceeds u32::MAX"));
        }
        col_ptr[i + 1] = sum as u32;
    }

    let nnz = col_ptr[new_n_cells] as usize;
    let mut row_idx = vec![0u32; nnz];
    let mut values = vec![0f32; nnz];
    let mut write_cursor = col_ptr[..new_n_cells].to_vec();

    for old_c in 0..matrix.n_cols {
        if !keep_cell[old_c] {
            continue;
        }
        let new_c = cell_map[old_c] as usize;
        let start = matrix.col_ptr[old_c] as usize;
        let end = matrix.col_ptr[old_c + 1] as usize;
        for i in start..end {
            let old_r = matrix.row_idx[i] as usize;
            if !keep_gene[old_r] {
                continue;
            }
            let new_r = gene_map[old_r];
            if new_r < 0 {
                return Err(Error::invalid("gene_map contains -1 for kept gene"));
            }
            let pos = write_cursor[new_c] as usize;
            write_cursor[new_c] += 1;
            row_idx[pos] = new_r as u32;
            values[pos] = matrix.values[i];
        }
    }

    let filtered = SparseCSC {
        n_rows: new_n_genes,
        n_cols: new_n_cells,
        col_ptr,
        row_idx,
        values,
    };
    filtered.validate()?;
    Ok(filtered)
}
