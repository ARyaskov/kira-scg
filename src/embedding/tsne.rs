//! Student-t embedding with exact and two-dimensional Barnes-Hut optimization.

mod quadtree;

use rand::{SeedableRng, rngs::StdRng};
use serde::{Deserialize, Serialize};

use super::{EmbeddingResult, Initialization, budget, initialize, product, squared_distance};
use crate::{
    Error, Result,
    neighbors::{self, KnnGraph, Metric, NeighborConfig},
};

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum TsneMethod {
    #[default]
    Exact,
    BarnesHut,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TsneConfig {
    pub method: TsneMethod,
    pub n_components: usize,
    pub perplexity: f64,
    pub early_exaggeration: f64,
    pub exaggeration_iters: usize,
    pub learning_rate: f64,
    pub initial_momentum: f64,
    pub final_momentum: f64,
    pub iterations: usize,
    /// Opening angle for Barnes-Hut. Zero evaluates repulsion directly.
    pub theta: f64,
    pub seed: u64,
    pub memory_budget_bytes: usize,
}

impl Default for TsneConfig {
    fn default() -> Self {
        Self {
            method: TsneMethod::Exact,
            n_components: 2,
            perplexity: 30.0,
            early_exaggeration: 12.0,
            exaggeration_iters: 250,
            learning_rate: 200.0,
            initial_momentum: 0.5,
            final_momentum: 0.8,
            iterations: 1000,
            theta: 0.5,
            seed: 42,
            memory_budget_bytes: 512 * 1024 * 1024,
        }
    }
}

impl TsneConfig {
    fn validate(&self, n: usize) -> Result<()> {
        if n < 2
            || self.n_components == 0
            || self.iterations == 0
            || !self.perplexity.is_finite()
            || !(1.0..n as f64).contains(&self.perplexity)
            || !self.early_exaggeration.is_finite()
            || self.early_exaggeration < 1.0
            || !self.learning_rate.is_finite()
            || self.learning_rate <= 0.0
            || !(0.0..1.0).contains(&self.initial_momentum)
            || !(0.0..1.0).contains(&self.final_momentum)
            || !(0.0..=1.0).contains(&self.theta)
            || (matches!(self.method, TsneMethod::BarnesHut) && self.n_components != 2)
        {
            return Err(Error::invalid(
                "invalid t-SNE configuration; Barnes-Hut requires two output components",
            ));
        }
        Ok(())
    }

    fn sparse_neighbors(&self, n: usize) -> usize {
        ((3.0 * self.perplexity).ceil() as usize).min(n - 1)
    }

    fn optimizer_bytes(&self, n: usize) -> Result<usize> {
        let vectors = product(product(n, self.n_components)?, 64)?;
        let tree = if matches!(self.method, TsneMethod::BarnesHut) {
            quadtree::workspace_bytes(n)?
        } else {
            0
        };
        Ok(vectors.saturating_add(tree))
    }
}

type Edge = (usize, usize, f64);

/// Fit a t-SNE embedding from row-major points using squared Euclidean distance.
pub fn fit(
    points: &[f32],
    dimensions: usize,
    config: &TsneConfig,
    initialization: Initialization<'_>,
) -> Result<EmbeddingResult> {
    if dimensions == 0
        || !points.len().is_multiple_of(dimensions)
        || points.iter().any(|value| !value.is_finite())
    {
        return Err(Error::invalid(
            "t-SNE input must be a finite row-major embedding",
        ));
    }
    let n = points.len() / dimensions;
    config.validate(n)?;
    if matches!(config.method, TsneMethod::BarnesHut) {
        return fit_points_with_neighbors(
            points,
            dimensions,
            &NeighborConfig::default(),
            config,
            initialization,
        );
    }
    let pairs = product(n, n)?;
    let bytes = product(pairs, 36)?
        .saturating_add(product(n, 24)?)
        .saturating_add(config.optimizer_bytes(n)?);
    budget(bytes, config.memory_budget_bytes)?;
    let mut conditional = vec![0.0; pairs];
    let mut row_distances = vec![0.0; n - 1];
    let mut workspace = vec![0.0; n - 1];
    for (i, left) in points.chunks_exact(dimensions).enumerate() {
        for (out, right) in row_distances.iter_mut().zip(
            points
                .chunks_exact(dimensions)
                .enumerate()
                .filter_map(|(j, row)| (i != j).then_some(row)),
        ) {
            *out = left
                .iter()
                .zip(right)
                .map(|(&a, &b)| (f64::from(a) - f64::from(b)).powi(2))
                .sum();
        }
        conditional_probabilities(&row_distances, config.perplexity, &mut workspace);
        conditional[i * n..i * n + i].copy_from_slice(&workspace[..i]);
        conditional[i * n + i + 1..(i + 1) * n].copy_from_slice(&workspace[i..]);
    }
    let mut edges = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        for j in i + 1..n {
            let probability = (conditional[i * n + j] + conditional[j * n + i]) / (2.0 * n as f64);
            if probability > 0.0 {
                edges.push((i, j, probability));
            }
        }
    }
    drop(conditional);
    optimize(n, &edges, config, initialization)
}

/// Search sparse t-SNE affinities with the requested exact or approximate neighbor backend.
pub fn fit_points_with_neighbors(
    points: &[f32],
    dimensions: usize,
    neighbor_config: &NeighborConfig,
    config: &TsneConfig,
    initialization: Initialization<'_>,
) -> Result<EmbeddingResult> {
    if dimensions == 0 || !points.len().is_multiple_of(dimensions) {
        return Err(Error::invalid("invalid t-SNE point dimensions"));
    }
    let n = points.len() / dimensions;
    config.validate(n)?;
    if !matches!(config.method, TsneMethod::BarnesHut) {
        return Err(Error::invalid(
            "sparse t-SNE affinity search requires Barnes-Hut mode",
        ));
    }
    let k = config.sparse_neighbors(n);
    let neighbors = neighbors::search(
        points,
        n,
        dimensions,
        &NeighborConfig {
            k,
            include_self: false,
            metric: Metric::SquaredEuclidean,
            memory_budget_bytes: neighbor_config
                .memory_budget_bytes
                .min(config.memory_budget_bytes),
            ..neighbor_config.clone()
        },
    )?;
    fit_neighbors(&neighbors, config, initialization)
}

/// Fit Barnes-Hut t-SNE from precomputed squared Euclidean neighbor distances.
pub fn fit_neighbors(
    neighbors: &KnnGraph,
    config: &TsneConfig,
    initialization: Initialization<'_>,
) -> Result<EmbeddingResult> {
    let n = neighbors.n_nodes();
    config.validate(n)?;
    if !matches!(config.method, TsneMethod::BarnesHut)
        || neighbors.metric() != Metric::SquaredEuclidean
    {
        return Err(Error::invalid(
            "precomputed sparse t-SNE affinities require Barnes-Hut mode and squared Euclidean distances",
        ));
    }
    let k = config.sparse_neighbors(n);
    let count = product(n, k)?;
    budget(
        product(count, 64)?
            .saturating_add(product(k, 24)?)
            .saturating_add(config.optimizer_bytes(n)?),
        config.memory_budget_bytes,
    )?;
    let mut directed = Vec::with_capacity(count);
    let mut selected_distances = Vec::with_capacity(k);
    let mut workspace = vec![0.0; k];
    for i in 0..n {
        let (indices, distances) = neighbors.row(i);
        let selected = indices
            .iter()
            .copied()
            .zip(distances.iter().copied())
            .filter(|&(j, _)| j as usize != i)
            .take(k);
        selected_distances.clear();
        selected_distances.extend(selected.clone().map(|(_, distance)| distance));
        if selected_distances.len() < k {
            return Err(Error::invalid(
                "t-SNE neighbor rows have fewer than ceil(3 * perplexity) non-self entries",
            ));
        }
        conditional_probabilities(&selected_distances, config.perplexity, &mut workspace);
        for ((j, _), &probability) in selected.zip(&workspace) {
            let j = j as usize;
            if probability > 0.0 {
                directed.push((i.min(j), i.max(j), probability / (2.0 * n as f64)));
            }
        }
    }
    directed.sort_unstable_by_key(|&(i, j, _)| (i, j));
    let mut edges = Vec::<Edge>::with_capacity(directed.len());
    for (i, j, probability) in directed {
        if let Some((left, right, weight)) = edges.last_mut()
            && *left == i
            && *right == j
        {
            *weight += probability;
        } else {
            edges.push((i, j, probability));
        }
    }
    optimize(n, &edges, config, initialization)
}

fn conditional_probabilities(distances: &[f64], perplexity: f64, output: &mut [f64]) {
    let min = distances.iter().copied().fold(f64::INFINITY, f64::min);
    let range = distances
        .iter()
        .fold(0.0_f64, |max, &distance| max.max(distance - min));
    if range == 0.0 {
        output.fill(1.0 / distances.len() as f64);
        return;
    }
    let target = perplexity.ln();
    let mut lower = 0.0_f64;
    let mut upper = f64::INFINITY;
    let mut beta = 1.0;
    for _ in 0..100 {
        let (mut sum, mut energy) = (0.0, 0.0);
        for (probability, &distance) in output.iter_mut().zip(distances) {
            let shift = beta * ((distance - min) / range);
            *probability = (-shift).exp();
            sum += *probability;
            energy += *probability * shift;
        }
        output
            .iter_mut()
            .for_each(|probability| *probability /= sum);
        let entropy = sum.ln() + energy / sum;
        if (entropy - target).abs() < 1e-7 {
            break;
        }
        if entropy > target {
            lower = beta;
        } else {
            upper = beta;
        }
        beta = if upper.is_finite() {
            lower + (upper - lower) * 0.5
        } else {
            2.0 * beta
        };
    }
}

fn optimize(
    n: usize,
    edges: &[Edge],
    config: &TsneConfig,
    initialization: Initialization<'_>,
) -> Result<EmbeddingResult> {
    let d = config.n_components;
    let mut rng = StdRng::seed_from_u64(config.seed);
    let mut positions = initialize(n, d, initialization, 1e-4, &mut rng)?;
    let mut velocities = vec![0.0_f64; positions.len()];
    let mut gains = vec![1.0_f64; positions.len()];
    let mut repulsive = vec![0.0; positions.len()];
    let mut attractive = vec![0.0; positions.len()];
    let mut means = vec![0.0; d];
    for iteration in 0..config.iterations {
        attractive.fill(0.0);
        repulsive.fill(0.0);
        let z = repulsion(&positions, d, config, &mut repulsive);
        for &(i, j, probability) in edges {
            let i = i * d;
            let j = j * d;
            let q = student_t(&positions, d, i, j);
            for dim in 0..d {
                let force = probability * q * (positions[i + dim] - positions[j + dim]);
                attractive[i + dim] += force;
                attractive[j + dim] -= force;
            }
        }
        let (exaggeration, momentum) = if iteration < config.exaggeration_iters {
            (config.early_exaggeration, config.initial_momentum)
        } else {
            (1.0, config.final_momentum)
        };
        means.fill(0.0);
        for index in 0..positions.len() {
            let gradient = 4.0 * (exaggeration * attractive[index] - repulsive[index] / z);
            gains[index] = if gradient.signum() != velocities[index].signum() {
                gains[index] + 0.2
            } else {
                (gains[index] * 0.8).max(0.01)
            };
            velocities[index] =
                momentum * velocities[index] - config.learning_rate * gains[index] * gradient;
            positions[index] += velocities[index];
            if !(positions[index] as f32).is_finite() {
                return Err(Error::invalid(
                    "t-SNE optimization diverged; reduce the learning rate",
                ));
            }
            means[index % d] += positions[index] / n as f64;
        }
        for row in positions.chunks_exact_mut(d) {
            for (position, &mean) in row.iter_mut().zip(&means) {
                *position -= mean;
            }
        }
    }
    repulsive.fill(0.0);
    let z = repulsion(&positions, d, config, &mut repulsive);
    let kl = edges
        .iter()
        .map(|&(i, j, p)| {
            let q = student_t(&positions, d, i * d, j * d) / z;
            2.0 * p * (p.ln() - q.ln())
        })
        .sum::<f64>();
    EmbeddingResult::new(positions, n, d, config.seed, config.iterations, Some(kl))
}

fn student_t(positions: &[f64], d: usize, i: usize, j: usize) -> f64 {
    1.0 / (1.0 + squared_distance(&positions[i..i + d], &positions[j..j + d]))
}

fn repulsion(positions: &[f64], d: usize, config: &TsneConfig, repulsive: &mut [f64]) -> f64 {
    if matches!(config.method, TsneMethod::BarnesHut) && config.theta > 0.0 {
        return quadtree::repulsion(positions, config.theta, repulsive);
    }
    let mut z = 0.0;
    for i in (0..positions.len()).step_by(d) {
        for j in (i + d..positions.len()).step_by(d) {
            let q = student_t(positions, d, i, j);
            z += 2.0 * q;
            for dim in 0..d {
                let force = q * q * (positions[i + dim] - positions[j + dim]);
                repulsive[i + dim] += force;
                repulsive[j + dim] -= force;
            }
        }
    }
    z
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_affinities_match_target_entropy() {
        let mut weights = [0.0; 4];
        conditional_probabilities(&[0.0, 1.0, 4.0, 9.0], 2.0, &mut weights);
        let entropy: f64 = weights.iter().map(|&p| -p * p.ln()).sum();
        assert!((entropy - 2.0_f64.ln()).abs() < 1e-7);
        assert!((weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(weights.windows(2).all(|w| w[0] > w[1]));
    }
}
