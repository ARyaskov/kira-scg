//! Sparse statistical primitives for canonical gene-by-cell CSC matrices.

use std::ops::Range;

use crate::Matrix;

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

pub(crate) fn cell_range(matrix: &Matrix, cell: usize) -> std::ops::Range<usize> {
    let offsets = matrix.col_ptr();
    // The validated CSC tail bounds every offset by values().len().
    offsets[cell] as usize..offsets[cell + 1] as usize
}

/// Access one cell's stored entries as (gene index, CSC value position).
pub(crate) fn cell_entries(
    matrix: &Matrix,
    cell: usize,
) -> impl Iterator<Item = (usize, usize)> + '_ {
    let positions = cell_range(matrix, cell);
    matrix.row_idx()[positions.clone()]
        .iter()
        .map(|&gene| gene as usize)
        .zip(positions)
}

pub(crate) fn cell_positions_for_genes(
    matrix: &Matrix,
    cell: usize,
    genes: &Range<usize>,
) -> Range<usize> {
    let range = cell_range(matrix, cell);
    let rows = &matrix.row_idx()[range.clone()];
    let first = if genes.start == 0 {
        0
    } else {
        rows.partition_point(|&row| (row as usize) < genes.start)
    };
    let last = if genes.end == matrix.n_genes() {
        rows.len()
    } else {
        rows.partition_point(|&row| (row as usize) < genes.end)
    };
    range.start + first..range.start + last
}

/// Per-gene moments over stored nonzero values, in CSC order.
///
/// Given a canonical matrix, each accumulator's count is the number of
/// expressing cells. Call `Moments::with_zeros` to include the full cell axis.
pub(crate) fn nonzero_gene_moments(
    matrix: &Matrix,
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
    first_gene: usize,
    offsets: Vec<usize>,
    entries: GeneEntries,
}

enum GeneEntries {
    Wide(Vec<(usize, usize)>),
    Narrow(Vec<(u32, u32)>),
    WidePositions(Vec<u32>, Vec<usize>),
}

impl GeneEntries {
    fn set(&mut self, index: usize, cell: usize, position: usize) {
        match self {
            Self::Wide(entries) => entries[index] = (cell, position),
            Self::Narrow(entries) => entries[index] = (cell as u32, position as u32),
            Self::WidePositions(cells, positions) => {
                cells[index] = cell as u32;
                positions[index] = position;
            }
        }
    }

    fn get(&self, index: usize) -> (usize, usize) {
        match self {
            Self::Wide(entries) => entries[index],
            Self::Narrow(entries) => {
                let (cell, position) = entries[index];
                (cell as usize, position as usize)
            }
            Self::WidePositions(cells, positions) => (cells[index] as usize, positions[index]),
        }
    }
}

impl<'a> GeneIndex<'a> {
    /// Build an index with borrowed slices of native-width positions.
    pub fn new(dataset: &'a Dataset) -> Result<Self> {
        Self::build(dataset, 0, &Self::gene_counts(dataset)?, false)
    }

    pub(crate) fn compact(dataset: &'a Dataset) -> Result<Self> {
        Self::compact_block(dataset, 0, &Self::gene_counts(dataset)?)
    }

    pub(crate) fn compact_block(
        dataset: &'a Dataset,
        first_gene: usize,
        counts: &[usize],
    ) -> Result<Self> {
        Self::build(dataset, first_gene, counts, true)
    }

    pub(crate) fn gene_counts(dataset: &Dataset) -> Result<Vec<usize>> {
        let mut counts = index_buffer(dataset.n_genes(), 0)?;
        for &gene in dataset.matrix().row_idx() {
            counts[gene as usize] += 1;
        }
        Ok(counts)
    }

    pub(crate) fn compact_entry_bytes(dataset: &Dataset) -> usize {
        if u32::try_from(dataset.n_cells()).is_ok() {
            if u32::try_from(dataset.nnz()).is_ok() {
                size_of::<(u32, u32)>()
            } else {
                size_of::<u32>() + size_of::<usize>()
            }
        } else {
            size_of::<(usize, usize)>()
        }
    }

    fn build(
        dataset: &'a Dataset,
        first_gene: usize,
        counts: &[usize],
        compact: bool,
    ) -> Result<Self> {
        let matrix = dataset.matrix();
        let offset_count = counts
            .len()
            .checked_add(1)
            .ok_or_else(|| Error::invalid("gene index dimension overflow"))?;
        let mut offsets = index_buffer(offset_count, 0usize)?;
        for (gene, &count) in counts.iter().enumerate() {
            offsets[gene + 1] = offsets[gene] + count;
        }
        let size = offsets[counts.len()];
        let mut cursor = index_buffer(counts.len(), 0usize)?;
        cursor.copy_from_slice(&offsets[..counts.len()]);
        let mut entries = if compact && u32::try_from(dataset.n_cells()).is_ok() {
            if u32::try_from(dataset.nnz()).is_ok() {
                GeneEntries::Narrow(index_buffer(size, (0, 0))?)
            } else {
                GeneEntries::WidePositions(index_buffer(size, 0u32)?, index_buffer(size, 0usize)?)
            }
        } else {
            GeneEntries::Wide(index_buffer(size, (0, 0))?)
        };
        let genes = first_gene..first_gene + counts.len();
        for cell in 0..dataset.n_cells() {
            for position in cell_positions_for_genes(matrix, cell, &genes) {
                let gene = matrix.row_idx()[position] as usize - first_gene;
                entries.set(cursor[gene], cell, position);
                cursor[gene] += 1;
            }
        }
        Ok(Self {
            dataset,
            first_gene,
            offsets,
            entries,
        })
    }

    /// Stored (cell index, CSC value position) pairs for a gene.
    pub fn positions(&self, gene: usize) -> Option<&[(usize, usize)]> {
        let gene = gene.checked_sub(self.first_gene)?;
        let range = self.offsets.get(gene..)?.windows(2).next()?;
        let GeneEntries::Wide(entries) = &self.entries else {
            return None;
        };
        Some(&entries[range[0]..range[1]])
    }

    pub(crate) fn position_iter(
        &self,
        gene: usize,
    ) -> Option<impl Iterator<Item = (usize, usize)> + '_> {
        let gene = gene.checked_sub(self.first_gene)?;
        let range = self.offsets.get(gene..)?.windows(2).next()?;
        Some((range[0]..range[1]).map(|index| self.entries.get(index)))
    }

    /// Stored (cell index, expression) pairs for a gene.
    pub fn values(&self, gene: usize) -> Option<impl Iterator<Item = (usize, f64)> + '_> {
        let values = self.dataset.matrix().values();
        let exact = self.dataset.integer_expression();
        Some(self.position_iter(gene)?.map(move |(cell, position)| {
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
