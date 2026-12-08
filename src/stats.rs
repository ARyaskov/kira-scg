//! Sparse statistical primitives for canonical gene-by-cell CSC matrices.

use kira_scio::SoaCscMatrix;

use crate::types::Dataset;
use crate::{Error, Result};

/// Welford moments for finite observations, mergeable with Chan's formula.
#[derive(Clone, Copy, Debug, Default)]
pub struct Moments {
    count: usize,
    mean: f64,
    m2: f64,
}

impl Moments {
    /// Add one finite observation.
    pub fn push(&mut self, value: f64) {
        self.count += 1;
        let delta = value - self.mean;
        self.mean += delta / self.count as f64;
        self.m2 += delta * (value - self.mean);
    }

    /// Merge moments from disjoint sets of observations.
    pub fn merge(&mut self, other: Self) {
        if other.count == 0 {
            return;
        }
        if self.count == 0 {
            *self = other;
            return;
        }
        let left = self.count as f64;
        let right = other.count as f64;
        let total = left + right;
        let delta = other.mean - self.mean;
        self.mean += delta * (right / total);
        self.m2 += other.m2 + delta * delta * (left * right / total);
        self.count += other.count;
    }

    /// Include implicit zeros up to the specified total observation count.
    pub fn with_zeros(mut self, total: usize) -> Option<Self> {
        let missing = total.checked_sub(self.count)?;
        if missing != 0 {
            let weight = self.count as f64 / total as f64;
            self.m2 += self.mean * self.mean * (missing as f64 * weight);
            self.mean *= weight;
            self.count = total;
        }
        Some(self)
    }

    pub fn count(self) -> usize {
        self.count
    }

    pub fn sum(self) -> f64 {
        self.mean * self.count as f64
    }

    pub fn mean(self) -> Option<f64> {
        (self.count != 0).then_some(self.mean)
    }

    pub fn population_variance(self) -> Option<f64> {
        (self.count != 0).then(|| self.m2 / self.count as f64)
    }

    pub fn sample_variance(self) -> Option<f64> {
        (self.count > 1).then(|| self.m2 / (self.count - 1) as f64)
    }
}

pub(crate) fn cell_range(matrix: &SoaCscMatrix, cell: usize) -> std::ops::Range<usize> {
    let offsets = matrix.col_ptr();
    // The validated CSC tail bounds every offset by values().len().
    offsets[cell] as usize..offsets[cell + 1] as usize
}

/// Access one cell's stored entries as (gene index, CSC value position).
pub(crate) fn cell_entries(
    matrix: &SoaCscMatrix,
    cell: usize,
) -> impl Iterator<Item = (usize, usize)> + '_ {
    let positions = cell_range(matrix, cell);
    matrix.row_idx()[positions.clone()]
        .iter()
        .map(|&gene| gene as usize)
        .zip(positions)
}

/// Per-gene moments over stored nonzero values, in CSC order.
///
/// Given a canonical matrix, each accumulator's count is the number of
/// expressing cells. Call `Moments::with_zeros` to include the full cell axis.
pub(crate) fn nonzero_gene_moments(
    matrix: &SoaCscMatrix,
    transform: impl Fn(f32) -> f64,
) -> Vec<Moments> {
    let mut genes = vec![Moments::default(); matrix.n_genes()];
    for (&gene, &value) in matrix.row_idx().iter().zip(matrix.values()) {
        genes[gene as usize].push(transform(value));
    }
    genes
}

/// A gene-major index borrowing the existing CSC values.
///
/// Building it takes linear time and stores one cell index and one CSC value
/// position per nonzero. Gene entries are ordered by cell index.
pub struct GeneIndex<'a> {
    dataset: &'a Dataset,
    offsets: Vec<usize>,
    entries: Vec<(usize, usize)>,
}

impl<'a> GeneIndex<'a> {
    pub fn new(dataset: &'a Dataset) -> Result<Self> {
        let matrix = dataset.matrix();
        let offset_count = dataset
            .n_genes()
            .checked_add(1)
            .ok_or_else(|| Error::invalid("gene index dimension overflow"))?;
        let mut offsets = index_buffer(offset_count, 0usize)?;
        for &gene in matrix.row_idx() {
            offsets[gene as usize + 1] += 1;
        }
        for gene in 1..offsets.len() {
            offsets[gene] += offsets[gene - 1];
        }
        let mut cursor = index_buffer(dataset.n_genes(), 0usize)?;
        cursor.copy_from_slice(&offsets[..dataset.n_genes()]);
        let mut entries = index_buffer(dataset.nnz(), (0usize, 0usize))?;
        for cell in 0..dataset.n_cells() {
            for (gene, position) in cell_entries(matrix, cell) {
                entries[cursor[gene]] = (cell, position);
                cursor[gene] += 1;
            }
        }
        Ok(Self {
            dataset,
            offsets,
            entries,
        })
    }

    /// Stored (cell index, CSC value position) pairs for a gene.
    pub fn positions(&self, gene: usize) -> Option<&[(usize, usize)]> {
        let range = self.offsets.get(gene..)?.windows(2).next()?;
        Some(&self.entries[range[0]..range[1]])
    }

    /// Stored (cell index, expression) pairs for a gene.
    pub fn values(&self, gene: usize) -> Option<impl Iterator<Item = (usize, f64)> + '_> {
        let values = self.dataset.matrix().values();
        let exact = self.dataset.integer_expression();
        Some(self.positions(gene)?.iter().map(move |&(cell, position)| {
            let value = match exact {
                Some(exact) => exact[position] as f64,
                None => f64::from(values[position]),
            };
            (cell, value)
        }))
    }
}

fn index_buffer<T: Clone>(len: usize, fill: T) -> Result<Vec<T>> {
    let mut buffer = Vec::new();
    buffer
        .try_reserve_exact(len)
        .map_err(|_| Error::invalid("cannot allocate gene index"))?;
    buffer.resize(len, fill);
    Ok(buffer)
}
