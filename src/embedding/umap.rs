//! Smooth KNN, fuzzy set operations, and UMAP embedding optimization.

mod spectral;

use rand::{RngExt, SeedableRng, rngs::StdRng};
use serde::{Deserialize, Serialize};

use super::{EmbeddingResult, Initialization, budget, initialize, product, squared_distance};
use crate::{
    Error, Result,
    graph::WeightedGraph,
    neighbors::{self, KnnGraph, NeighborConfig},
};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UmapConfig {
    /// Number of neighbors including the observation itself, as in UMAP.
    pub n_neighbors: usize,
    pub n_components: usize,
    pub min_dist: f64,
    pub spread: f64,
    pub local_connectivity: f64,
    pub set_op_mix_ratio: f64,
    pub repulsion_strength: f64,
    pub negative_sample_rate: usize,
    pub learning_rate: f64,
    pub n_epochs: usize,
    pub seed: u64,
    pub memory_budget_bytes: usize,
}

impl Default for UmapConfig {
    fn default() -> Self {
        Self {
            n_neighbors: 15,
            n_components: 2,
            min_dist: 0.1,
            spread: 1.0,
            local_connectivity: 1.0,
            set_op_mix_ratio: 1.0,
            repulsion_strength: 1.0,
            negative_sample_rate: 5,
            learning_rate: 1.0,
            n_epochs: 500,
            seed: 42,
            memory_budget_bytes: 512 * 1024 * 1024,
        }
    }
}

impl UmapConfig {
    fn validate(&self) -> Result<()> {
        if self.n_neighbors < 2
            || self.n_components == 0
            || self.n_epochs == 0
            || self.negative_sample_rate == 0
            || !self.spread.is_finite()
            || self.spread <= 0.0
            || !(0.0..=self.spread).contains(&self.min_dist)
            || !(0.0..=1.0).contains(&self.set_op_mix_ratio)
            || !self.local_connectivity.is_finite()
            || self.local_connectivity < 0.0
            || !self.repulsion_strength.is_finite()
            || self.repulsion_strength < 0.0
            || !self.learning_rate.is_finite()
            || self.learning_rate <= 0.0
        {
            return Err(Error::invalid("invalid UMAP configuration"));
        }
        Ok(())
    }
}

pub struct UmapResult {
    pub embedding: EmbeddingResult,
    pub graph: WeightedGraph,
    pub rho: Vec<f64>,
    pub sigma: Vec<f64>,
}

pub struct FuzzyGraph {
    pub graph: WeightedGraph,
    pub rho: Vec<f64>,
    pub sigma: Vec<f64>,
}

/// Search the selected metric and dimensions, then construct and embed a fuzzy graph.
pub fn fit_points(
    points: &[f32],
    n_cells: usize,
    dimensions: usize,
    neighbor_config: &NeighborConfig,
    config: &UmapConfig,
    initialization: Initialization<'_>,
) -> Result<UmapResult> {
    config.validate()?;
    if n_cells < 2 {
        return Err(Error::invalid("UMAP requires at least two observations"));
    }
    // Search non-self neighbors so duplicate points cannot displace an implicit self entry.
    let neighbors = neighbors::search(
        points,
        n_cells,
        dimensions,
        &NeighborConfig {
            k: config.n_neighbors.min(n_cells) - 1,
            include_self: false,
            memory_budget_bytes: neighbor_config
                .memory_budget_bytes
                .min(config.memory_budget_bytes),
            ..neighbor_config.clone()
        },
    )?;
    fit(&neighbors, config, initialization)
}

pub fn fit(
    neighbors: &KnnGraph,
    config: &UmapConfig,
    initialization: Initialization<'_>,
) -> Result<UmapResult> {
    let FuzzyGraph { graph, rho, sigma } = fuzzy_graph(neighbors, config)?;
    let embedding = fit_graph(&graph, config, initialization)?;
    Ok(UmapResult {
        embedding,
        graph,
        rho,
        sigma,
    })
}

/// Construct UMAP memberships from sorted neighbor distances.
/// Each row contributes up to `n_neighbors - 1` non-self neighbors.
pub fn fuzzy_graph(neighbors: &KnnGraph, config: &UmapConfig) -> Result<FuzzyGraph> {
    config.validate()?;
    let n = neighbors.n_nodes();
    if n < 2 {
        return Err(Error::invalid("UMAP requires at least two observations"));
    }
    let k = config.n_neighbors.min(n) - 1;
    let arc_count = product(n, k)?;
    budget(
        product(arc_count, 80)?.saturating_add(product(n, 64)?),
        config.memory_budget_bytes,
    )?;
    let selected = |row: usize| {
        let (indices, distances) = neighbors.row(row);
        indices
            .iter()
            .copied()
            .zip(distances.iter().copied())
            .filter(move |&(index, _)| index as usize != row)
            .take(k)
    };
    let mut sum = 0.0;
    for row in 0..n {
        let mut found = 0;
        for (_, distance) in selected(row) {
            sum += distance / (n as f64 * (k + 1) as f64);
            found += 1;
        }
        if found < k {
            return Err(Error::invalid(
                "UMAP neighbor rows contain fewer non-self neighbors than requested",
            ));
        }
    }
    let global_mean = sum;
    let mut rho = Vec::with_capacity(n);
    let mut sigma = Vec::with_capacity(n);
    let mut directed = Vec::with_capacity(arc_count);
    let mut distances = Vec::with_capacity(k);
    for row in 0..n {
        distances.clear();
        distances.extend(selected(row).map(|(_, distance)| distance));
        let (radius, bandwidth) =
            smooth_distances(&distances, config.local_connectivity, global_mean);
        rho.push(radius);
        sigma.push(bandwidth);
        for (index, distance) in selected(row) {
            let weight = (-(distance - radius).max(0.0) / bandwidth).exp();
            let row = row as u32;
            directed.push((row.min(index), row.max(index), weight));
        }
    }
    directed.sort_unstable_by_key(|&(left, right, _)| (left, right));
    let mut symmetric = Vec::with_capacity(2 * directed.len());
    let mut arcs = directed.into_iter().peekable();
    while let Some((left, right, first)) = arcs.next() {
        let second = if arcs
            .peek()
            .is_some_and(|arc| arc.0 == left && arc.1 == right)
        {
            arcs.next().map_or(0.0, |arc| arc.2)
        } else {
            0.0
        };
        let intersection = first * second;
        let union = first + second - intersection;
        let weight = (config.set_op_mix_ratio * union
            + (1.0 - config.set_op_mix_ratio) * intersection)
            .clamp(0.0, 1.0) as f32;
        if weight > 0.0 {
            symmetric.push((left, right, weight));
            symmetric.push((right, left, weight));
        }
    }
    symmetric.sort_unstable_by_key(|&(row, col, _)| (row, col));
    let mut offsets = vec![0_u64; n + 1];
    let mut indices = Vec::with_capacity(symmetric.len());
    let mut weights = Vec::with_capacity(symmetric.len());
    for (row, col, weight) in symmetric {
        offsets[row as usize + 1] += 1;
        indices.push(col);
        weights.push(weight);
    }
    for row in 0..n {
        offsets[row + 1] += offsets[row];
    }
    Ok(FuzzyGraph {
        graph: WeightedGraph::new(offsets, indices, weights)?,
        rho,
        sigma,
    })
}

fn smooth_distances(distances: &[f64], connectivity: f64, global_mean: f64) -> (f64, f64) {
    let nonzero = distances.partition_point(|&distance| distance == 0.0);
    let positive = &distances[nonzero..];
    let lower = connectivity.floor() as usize;
    let fraction = connectivity.fract();
    let radius = if positive.is_empty() {
        0.0
    } else if lower >= positive.len() {
        positive[positive.len() - 1]
    } else if lower == 0 {
        fraction * positive[0]
    } else {
        positive[lower - 1] + fraction * (positive[lower] - positive[lower - 1])
    };
    let target = ((distances.len() + 1) as f64).log2();
    let local_mean: f64 = distances
        .iter()
        .map(|distance| distance / (distances.len() + 1) as f64)
        .sum();
    let scale = distances
        .last()
        .copied()
        .unwrap_or(0.0)
        .max(f64::MIN_POSITIVE);
    let mut low = 0.0;
    let mut high = f64::INFINITY;
    let mut sigma = scale;
    for _ in 0..64 {
        let sum: f64 = distances
            .iter()
            .map(|&distance| (-(distance - radius).max(0.0) / sigma).exp())
            .sum();
        if (sum - target).abs() < 1e-6 {
            break;
        }
        if sum > target {
            high = sigma;
        } else {
            low = sigma;
        }
        sigma = if high.is_finite() {
            low + (high - low) * 0.5
        } else {
            sigma * 2.0
        };
        if !sigma.is_finite() {
            sigma = f64::MAX;
            break;
        }
    }
    let floor = 1e-3
        * if radius > 0.0 {
            local_mean
        } else {
            global_mean
        };
    (radius, sigma.max(floor).max(f64::MIN_POSITIVE))
}

/// Fit the UMAP distance curve `1 / (1 + a * distance^(2*b))`.
pub fn curve_parameters(min_dist: f64, spread: f64) -> Result<(f64, f64)> {
    if !spread.is_finite() || spread <= 0.0 || !(0.0..=spread).contains(&min_dist) {
        return Err(Error::invalid(
            "UMAP requires positive spread and min_dist in [0, spread]",
        ));
    }
    // Fit in units of spread, with positive parameters via a log parametrization.
    let min_dist = min_dist / spread;
    let mut params = [0.0_f64; 2];
    let mut damping = 1e-3;
    let evaluate = |[log_a, log_b]: [f64; 2]| {
        let b = log_b.exp();
        let (mut error, mut gradient, mut hessian) = (0.0, [0.0; 2], [0.0; 3]);
        for sample in 1..300 {
            let x = 3.0 * f64::from(sample) / 299.0;
            let power = 2.0 * b * x.ln();
            let fit = 1.0 / (1.0 + (log_a + power).exp());
            let target = (-(x - min_dist).max(0.0)).exp();
            let residual = fit - target;
            let j0 = -fit * (1.0 - fit);
            let j1 = j0 * power;
            error += residual * residual;
            gradient[0] += j0 * residual;
            gradient[1] += j1 * residual;
            hessian[0] += j0 * j0;
            hessian[1] += j0 * j1;
            hessian[2] += j1 * j1;
        }
        (error, gradient, hessian)
    };
    let (mut error, mut gradient, mut hessian) = evaluate(params);
    let mut converged = false;
    for _ in 0..100 {
        let [h00, h01, h11] = hessian;
        let h00 = h00 + damping;
        let h11 = h11 + damping;
        let det = h00 * h11 - h01 * h01;
        let [g0, g1] = gradient;
        if g0.abs().max(g1.abs()) < 1e-9 {
            converged = true;
            break;
        }
        let candidate = [
            params[0] - (h11 * g0 - h01 * g1) / det,
            params[1] - (h00 * g1 - h01 * g0) / det,
        ];
        let (new_error, new_gradient, new_hessian) = evaluate(candidate);
        if new_error < error {
            let improvement = error - new_error;
            params = candidate;
            error = new_error;
            gradient = new_gradient;
            hessian = new_hessian;
            damping = (damping * 0.25).max(1e-12);
            if improvement < 1e-14 {
                converged = true;
                break;
            }
        } else {
            damping *= 4.0;
        }
    }
    let b = params[1].exp();
    let a = (params[0] - 2.0 * b * spread.ln()).exp();
    if !converged || !a.is_finite() || a <= 0.0 || !b.is_finite() || b <= 0.0 {
        return Err(Error::invalid(
            "UMAP distance curve did not converge for this spread",
        ));
    }
    Ok((a, b))
}

struct EdgeSchedule {
    head: usize,
    tail: usize,
    interval: f64,
    next_positive: f64,
    next_negative: f64,
}

/// Optimize a validated, symmetric, loop-free fuzzy membership graph.
pub fn fit_graph(
    graph: &WeightedGraph,
    config: &UmapConfig,
    initialization: Initialization<'_>,
) -> Result<EmbeddingResult> {
    config.validate()?;
    let n = graph.n_nodes();
    let d = config.n_components;
    if n < 2 {
        return Err(Error::invalid("UMAP requires at least two observations"));
    }
    let spectral_bytes = if matches!(initialization, Initialization::Spectral) {
        spectral::workspace_bytes(n, d)?
    } else {
        0
    };
    budget(
        product(product(n, d)?, 16)?
            .saturating_add(spectral_bytes)
            .saturating_add(product(graph.indices().len(), size_of::<EdgeSchedule>())?),
        config.memory_budget_bytes,
    )?;
    let (a, b) = curve_parameters(config.min_dist, config.spread)?;
    let max_weight = graph.weights().iter().copied().fold(0.0_f32, f32::max);
    let min_weight = f64::from(max_weight) / config.n_epochs as f64;
    let mut edges = Vec::new();
    for head in 0..n {
        let (indices, weights) = graph.row(head);
        for (&tail, &weight) in indices.iter().zip(weights) {
            let tail = tail as usize;
            let (opposite, strengths) = graph.row(tail);
            if head == tail
                || !(0.0..=1.0).contains(&weight)
                || opposite
                    .binary_search(&(head as u32))
                    .ok()
                    .is_none_or(|index| strengths[index] != weight)
            {
                return Err(Error::invalid(
                    "UMAP input must be a symmetric, loop-free fuzzy graph with weights in [0, 1]",
                ));
            }
            if weight > 0.0 && f64::from(weight) >= min_weight {
                let interval = f64::from(max_weight) / f64::from(weight);
                edges.push(EdgeSchedule {
                    head,
                    tail,
                    interval,
                    next_positive: interval,
                    next_negative: interval / config.negative_sample_rate as f64,
                });
            }
        }
    }
    let mut rng = StdRng::seed_from_u64(config.seed);
    let mut coordinates = if matches!(initialization, Initialization::Spectral) {
        spectral::initialize(graph, d, &mut rng)?
    } else {
        initialize(n, d, initialization, 10.0, &mut rng)?
    };

    for epoch in 0..config.n_epochs {
        let time = epoch as f64;
        let alpha = config.learning_rate * (1.0 - time / config.n_epochs as f64);
        for edge in &mut edges {
            if edge.next_positive > time {
                continue;
            }
            let head = edge.head * d;
            let tail = edge.tail * d;
            let r2 = squared_distance(&coordinates[head..head + d], &coordinates[tail..tail + d]);
            if r2 > 0.0 {
                let power = a * r2.powf(b);
                let coefficient = -2.0 * b * (1.0 - 1.0 / (1.0 + power)) / r2;
                for dim in 0..d {
                    let update = clip_gradient(
                        coefficient * (coordinates[head + dim] - coordinates[tail + dim]),
                    ) * alpha;
                    coordinates[head + dim] += update;
                    coordinates[tail + dim] -= update;
                }
            }
            edge.next_positive += edge.interval;

            let negative_interval = edge.interval / config.negative_sample_rate as f64;
            let samples = ((time - edge.next_negative) / negative_interval).max(0.0) as usize;
            for _ in 0..samples {
                let sampled = rng.random_range(0..n) * d;
                if sampled == head {
                    continue;
                }
                let r2 = squared_distance(
                    &coordinates[head..head + d],
                    &coordinates[sampled..sampled + d],
                );
                if r2 > 0.0 {
                    let coefficient = 2.0 * config.repulsion_strength * b
                        / ((0.001 + r2) * (1.0 + a * r2.powf(b)));
                    for dim in 0..d {
                        let update = clip_gradient(
                            coefficient * (coordinates[head + dim] - coordinates[sampled + dim]),
                        );
                        coordinates[head + dim] += update * alpha;
                    }
                }
            }
            edge.next_negative += samples as f64 * negative_interval;
        }
        if coordinates.iter().any(|&value| !(value as f32).is_finite()) {
            return Err(Error::invalid(
                "UMAP optimization diverged; reduce the learning rate",
            ));
        }
    }
    EmbeddingResult::new(coordinates, n, d, config.seed, config.n_epochs, None)
}

fn clip_gradient(value: f64) -> f64 {
    value.clamp(-4.0, 4.0)
}
