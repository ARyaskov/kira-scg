//! Low-dimensional embeddings of cell-aligned numerical inputs.

pub mod tsne;
pub mod umap;

use rand::{RngExt, rngs::StdRng};
use serde::Serialize;

use crate::{Error, Result};

#[derive(Clone, Copy, Debug)]
pub enum Initialization<'a> {
    Spectral,
    Random,
    /// Row-major coordinates with the output embedding shape.
    Coordinates(&'a [f32]),
    /// First output-dimension columns of row-major PCA scores.
    Pca {
        scores: &'a [f32],
        dimensions: usize,
    },
}

#[derive(Debug, Serialize)]
pub struct EmbeddingResult {
    /// Row-major output, in the input cell order.
    pub coordinates: Vec<f32>,
    pub n_cells: usize,
    pub n_components: usize,
    pub seed: u64,
    pub iterations: usize,
    /// Final objective estimate for t-SNE.
    pub kl_divergence: Option<f64>,
}

impl EmbeddingResult {
    fn new(
        coordinates: Vec<f64>,
        n_cells: usize,
        n_components: usize,
        seed: u64,
        iterations: usize,
        kl_divergence: Option<f64>,
    ) -> Result<Self> {
        if coordinates.iter().any(|&value| !(value as f32).is_finite())
            || kl_divergence.is_some_and(|value| !value.is_finite())
        {
            return Err(Error::invalid(
                "embedding optimization diverged; reduce the learning rate",
            ));
        }
        Ok(Self {
            coordinates: coordinates.into_iter().map(|value| value as f32).collect(),
            n_cells,
            n_components,
            seed,
            iterations,
            kl_divergence,
        })
    }
}

fn product(a: usize, b: usize) -> Result<usize> {
    a.checked_mul(b)
        .filter(|&size| size <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("embedding dimensions overflow"))
}

fn budget(bytes: usize, limit: usize) -> Result<()> {
    if bytes > limit {
        return Err(Error::invalid(format!(
            "embedding requires up to {bytes} working bytes, above budget {limit}"
        )));
    }
    Ok(())
}

fn initialize(
    n: usize,
    dimensions: usize,
    initialization: Initialization<'_>,
    scale: f64,
    rng: &mut StdRng,
) -> Result<Vec<f64>> {
    let size = product(n, dimensions)?;
    match initialization {
        Initialization::Random => Ok((0..size).map(|_| rng.random_range(-scale..scale)).collect()),
        Initialization::Coordinates(values)
            if values.len() == size && values.iter().all(|value| value.is_finite()) =>
        {
            Ok(values.iter().map(|&value| f64::from(value)).collect())
        }
        Initialization::Pca {
            scores,
            dimensions: stride,
        } if stride >= dimensions
            && scores.len() == product(n, stride)?
            && scores.iter().all(|value| value.is_finite()) =>
        {
            let mut result = Vec::with_capacity(size);
            for row in scores.chunks_exact(stride) {
                result.extend(row[..dimensions].iter().map(|&value| f64::from(value)));
            }
            let maximum = result
                .iter()
                .fold(0.0_f64, |max, value| max.max(value.abs()));
            if maximum > 0.0 {
                result
                    .iter_mut()
                    .for_each(|value| *value *= scale / maximum);
            }
            Ok(result)
        }
        Initialization::Spectral => Err(Error::invalid(
            "spectral initialization requires a fuzzy graph",
        )),
        _ => Err(Error::invalid(
            "initial embedding has the wrong shape or non-finite values",
        )),
    }
}

fn squared_distance(left: &[f64], right: &[f64]) -> f64 {
    left.iter()
        .zip(right)
        .map(|(&left, &right)| (left - right).powi(2))
        .sum()
}
