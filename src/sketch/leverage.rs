use std::{cmp::Ordering, collections::BinaryHeap};

use faer::{Mat, Side};
use rand::{RngExt, SeedableRng, rngs::StdRng};
use rand_distr::StandardNormal;

use super::{Sampling, disk::DiskMatrix};
use crate::{Error, Result, types::sum_integer_counts};

pub(super) const SCALE_FACTOR: f64 = 10000.0;

pub(super) fn library(disk: &DiskMatrix, row: &[(u32, u64)]) -> Result<u64> {
    sum_integer_counts(
        row.iter()
            .filter(|&&(gene, _)| disk.genes[gene as usize].is_rna())
            .map(|&(_, value)| value),
    )
}

pub(super) fn normalized(count: u64, total: u64) -> f64 {
    // Match the f32 storage of the normalized expression operator.
    f64::from((count as f64 * (SCALE_FACTOR / total as f64)).ln_1p() as f32)
}

pub(super) struct Leverage {
    omega: Vec<f64>,
    center: Vec<f64>,
    whitening: Vec<f64>,
    width: usize,
}

impl Leverage {
    pub(super) fn fit(disk: &DiskMatrix, width: usize, seed: u64, budget: usize) -> Result<Self> {
        if width == 0
            || disk
                .genes
                .len()
                .checked_mul(width)
                .and_then(|x| x.checked_add(width.checked_mul(width)?.checked_mul(12)?))
                .and_then(|x| x.checked_mul(8))
                .is_none_or(|x| x > budget)
        {
            return Err(Error::invalid(
                "leverage sketch workspace exceeds memory budget",
            ));
        }
        let mut rng = StdRng::seed_from_u64(seed);
        let omega = (0..(disk.genes.len() * width))
            .map(|_| rng.sample(StandardNormal))
            .collect();
        let mut model = Self {
            omega,
            center: vec![0.; width],
            whitening: Vec::new(),
            width,
        };
        let mut count = 0u64;
        let mut row = vec![0.; width];
        let mut delta = vec![0.; width];
        let mut gram = Mat::zeros(width, width);
        disk.visit(|_, _, sparse| {
            let total = library(disk, sparse)?;
            if total == 0 {
                return Ok(());
            }
            count += 1;
            model.range(disk, sparse, total, &mut row);
            for i in 0..width {
                delta[i] = row[i] - model.center[i];
                model.center[i] += delta[i] / count as f64;
            }
            for i in 0..width {
                for j in 0..=i {
                    gram[(i, j)] += delta[i] * (row[j] - model.center[j]);
                }
            }
            Ok(())
        })?;
        if count < 2 {
            return Err(Error::invalid(
                "sketching requires at least two nonempty RNA cells",
            ));
        }
        model.whitening = whiten(gram)?;
        Ok(model)
    }

    fn range(&self, disk: &DiskMatrix, row: &[(u32, u64)], total: u64, out: &mut [f64]) {
        out.fill(0.);
        for &(gene, count) in row {
            let gene = gene as usize;
            if disk.genes[gene].is_rna() {
                let value = normalized(count, total);
                for (acc, &weight) in out
                    .iter_mut()
                    .zip(&self.omega[gene * self.width..(gene + 1) * self.width])
                {
                    *acc += weight * value;
                }
            }
        }
    }

    fn score(&self, disk: &DiskMatrix, row: &[(u32, u64)], total: u64, work: &mut [f64]) -> f64 {
        self.range(disk, row, total, work);
        for (x, mean) in work.iter_mut().zip(&self.center) {
            *x -= mean;
        }
        self.whitening
            .chunks_exact(self.width)
            .map(|weights| score_squared(work, weights))
            .sum::<f64>()
            .clamp(0., 1.)
    }
}

fn score_squared(row: &[f64], weights: &[f64]) -> f64 {
    row.iter()
        .zip(weights)
        .map(|(x, w)| x * w)
        .sum::<f64>()
        .powi(2)
}

fn whiten(gram: Mat<f64>) -> Result<Vec<f64>> {
    let width = gram.ncols();
    let eig = gram
        .self_adjoint_eigen(Side::Lower)
        .map_err(|e| Error::linalg("sketch: gram", format!("{e:?}")))?;
    let largest = (0..width).map(|i| eig.S()[i]).fold(0.0_f64, f64::max);
    let tolerance = largest * width as f64 * f64::EPSILON;
    let mut whitening = Vec::new();
    for i in 0..width {
        let eigen = eig.S()[i];
        if eigen > tolerance {
            whitening.extend((0..width).map(|j| eig.U()[(j, i)] / eigen.sqrt()));
        }
    }
    Ok(whitening)
}

#[derive(Debug)]
struct Candidate {
    row: usize,
    priority: f64,
}

impl PartialEq for Candidate {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Candidate {}
impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.priority
            .total_cmp(&other.priority)
            .then(self.row.cmp(&other.row))
    }
}

pub(super) fn sample(
    disk: &DiskMatrix,
    method: Sampling,
    size: usize,
    width: usize,
    seed: u64,
    budget: usize,
    mut record: impl FnMut(usize, &str, f64) -> Result<()>,
) -> Result<Vec<usize>> {
    let model = match method {
        Sampling::Uniform => None,
        Sampling::Leverage => Some(Leverage::fit(disk, width, seed, budget)?),
    };
    let mut heap = BinaryHeap::new();
    let mut rng = StdRng::seed_from_u64(seed ^ 0x517cc1b727220a95);
    let mut work = vec![0.; width];
    disk.visit(|i, barcode, row| {
        let total = library(disk, row)?;
        let score = if total == 0 {
            0.
        } else {
            model
                .as_ref()
                .map_or(1., |m| m.score(disk, row, total, &mut work))
        };
        record(i, barcode, score)?;
        if total != 0 {
            // Exponential race sampling produces a draw without replacement.
            let priority = -rng.random_range(f64::MIN_POSITIVE..1.0).ln() / score.max(f64::EPSILON);
            let candidate = Candidate { row: i, priority };
            if heap.len() < size {
                heap.push(candidate);
            } else if heap.peek().is_some_and(|last| candidate < *last) {
                *heap.peek_mut().unwrap() = candidate;
            }
        }
        Ok(())
    })?;
    if heap.len() < size {
        return Err(Error::invalid(
            "requested sketch exceeds the number of nonempty RNA cells",
        ));
    }
    let mut selected: Vec<_> = heap.into_iter().map(|x| x.row).collect();
    selected.sort_unstable();
    Ok(selected)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn whitening_recovers_rank_one_leverage() {
        let gram = Mat::from_fn(2, 2, |i, j| [1., 2.][i] * [1., 2.][j] * 2.);
        let w = whiten(gram).unwrap();
        assert_eq!(w.len(), 2);
        for (row, expected) in [([-1., -2.], 0.5), ([0., 0.], 0.), ([1., 2.], 0.5)] {
            assert!((score_squared(&row, &w) - expected).abs() < 1e-12);
        }
    }
}
