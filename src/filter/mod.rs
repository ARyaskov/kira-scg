use kira_scio::SoaCscMatrix;
use serde::Serialize;

use crate::error::{Error, Result};
use crate::qc::{CellQC, GeneQC};
use crate::types::{Dataset, DatasetParts};

#[derive(Debug, Clone, Copy)]
pub struct FilterConfig {
    pub min_genes_per_cell: u32,
    pub max_pct_mt: f32,
    pub min_cells_per_gene: u32,
}

#[derive(Debug, Clone, Copy, Default, Serialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum FilterOrder {
    #[default]
    Simultaneous,
    CellsFirst,
}

impl FilterOrder {
    pub fn name(self) -> &'static str {
        match self {
            Self::Simultaneous => "simultaneous",
            Self::CellsFirst => "cells-first",
        }
    }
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

/// Keep the selected axes in their original order.
pub fn filter_dataset(dataset: Dataset, keep_gene: &[bool], keep_cell: &[bool]) -> Result<Dataset> {
    if keep_gene.len() != dataset.n_genes() || keep_cell.len() != dataset.n_cells() {
        return Err(Error::invalid(
            "filter mask length does not match dataset dimensions",
        ));
    }
    if keep_gene.iter().all(|&keep| keep) && keep_cell.iter().all(|&keep| keep) {
        return Ok(dataset);
    }
    let DatasetParts {
        matrix,
        genes,
        cells,
        integer_values,
        expression,
        cell_metadata,
        feature_metadata,
    } = dataset.into_parts();
    let mut new_n_genes = 0;
    let gene_map: Vec<_> = keep_gene
        .iter()
        .map(|&keep| {
            keep.then(|| {
                let index = new_n_genes;
                new_n_genes += 1;
                index
            })
        })
        .collect();
    let old_cells: Vec<_> = keep_cell
        .iter()
        .enumerate()
        .filter_map(|(cell, &keep)| keep.then_some(cell))
        .collect();

    let count = |&cell: &usize| {
        matrix.row_idx[matrix.col_ptr[cell]..matrix.col_ptr[cell + 1]]
            .iter()
            .filter(|&&gene| gene_map[gene].is_some())
            .count()
    };
    #[cfg(feature = "threads")]
    use rayon::prelude::*;
    #[cfg(feature = "threads")]
    let counts: Vec<_> = old_cells.par_iter().map(count).collect();
    #[cfg(not(feature = "threads"))]
    let counts: Vec<_> = old_cells.iter().map(count).collect();

    let mut col_ptr = Vec::with_capacity(old_cells.len() + 1);
    col_ptr.push(0);
    let mut nnz = 0;
    for &count in &counts {
        nnz += count;
        col_ptr.push(nnz);
    }
    let mut row_idx = vec![0; nnz];
    let mut values = vec![0.0; nnz];
    let mut rows = row_idx.as_mut_slice();
    let mut data = values.as_mut_slice();
    let windows: Vec<_> = old_cells
        .iter()
        .zip(counts)
        .map(|(&cell, count)| {
            let (out_rows, rest_rows) = std::mem::take(&mut rows).split_at_mut(count);
            let (out_values, rest_values) = std::mem::take(&mut data).split_at_mut(count);
            rows = rest_rows;
            data = rest_values;
            (cell, out_rows, out_values)
        })
        .collect();
    let fill = |(cell, out_rows, out_values): (usize, &mut [usize], &mut [f32])| {
        let range = matrix.col_ptr[cell]..matrix.col_ptr[cell + 1];
        let source = matrix.row_idx[range.clone()]
            .iter()
            .zip(&matrix.values[range]);
        let selected = source.filter_map(|(&gene, &value)| gene_map[gene].map(|row| (row, value)));
        for ((row, value), (out_row, out_value)) in
            selected.zip(out_rows.iter_mut().zip(out_values))
        {
            *out_row = row;
            *out_value = value;
        }
    };
    #[cfg(feature = "threads")]
    windows.into_par_iter().for_each(fill);
    #[cfg(not(feature = "threads"))]
    windows.into_iter().for_each(fill);

    let integer_values = integer_values.map(|mut counts| {
        let mut next = 0;
        // Selected positions retain their original order, so compaction can reuse the buffer.
        for &cell in &old_cells {
            for pos in matrix.col_ptr[cell]..matrix.col_ptr[cell + 1] {
                if gene_map[matrix.row_idx[pos]].is_some() {
                    counts[next] = counts[pos];
                    next += 1;
                }
            }
        }
        counts.truncate(next);
        counts
    });
    let matrix = SoaCscMatrix {
        n_cells: old_cells.len(),
        n_genes: new_n_genes,
        col_ptr,
        row_idx,
        values,
    };
    let genes = genes
        .into_iter()
        .zip(keep_gene)
        .filter_map(|(gene, &keep)| keep.then_some(gene))
        .collect();
    let cells = cells
        .into_iter()
        .zip(keep_cell)
        .filter_map(|(cell, &keep)| keep.then_some(cell))
        .collect();
    Ok(Dataset::from_filtered(DatasetParts {
        cell_metadata: cell_metadata.filter(keep_cell, old_cells.len()),
        feature_metadata: feature_metadata.filter(keep_gene, new_n_genes),
        matrix,
        genes,
        cells,
        integer_values,
        expression,
    }))
}
