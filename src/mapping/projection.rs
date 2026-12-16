use rand::{Rng, SeedableRng, rngs::StdRng};

use crate::{Error, Result, embedding::umap::curve_parameters};

use super::{
    Args,
    alignment::{Mapped, nearest, ranks},
};

pub(crate) struct ProjectionConfig {
    pub neighbors: usize,
    pub min_dist: f64,
    pub spread: f64,
    pub epochs: usize,
    pub seed: u64,
}

pub(super) fn project(
    mapped: &Mapped,
    coordinates: &[[f64; 2]],
    reference_ids: &[String],
    query_ids: &[String],
    args: &Args,
) -> Result<Vec<[f64; 2]>> {
    transform(
        &mapped.reference,
        &mapped.query,
        coordinates,
        reference_ids,
        query_ids,
        ProjectionConfig {
            neighbors: args.umap_neighbors,
            min_dist: args.umap_min_dist,
            spread: args.umap_spread,
            epochs: args.umap_epochs,
            seed: args.seed,
        },
    )
}

/// Optimize query positions against fixed reference coordinates.
pub(crate) fn transform(
    reference: &[Vec<f64>],
    query: &[Vec<f64>],
    coordinates: &[[f64; 2]],
    reference_ids: &[String],
    query_ids: &[String],
    config: ProjectionConfig,
) -> Result<Vec<[f64; 2]>> {
    let dims = reference.first().map_or(0, Vec::len);
    if dims == 0
        || reference.len() < 2
        || reference.len() != reference_ids.len()
        || reference.len() != coordinates.len()
        || query.len() != query_ids.len()
        || config.neighbors < 2
        || config.epochs == 0
        || reference
            .iter()
            .chain(query)
            .any(|v| v.len() != dims || v.iter().any(|v| !v.is_finite()))
        || coordinates.iter().flatten().any(|v| !v.is_finite())
    {
        return Err(Error::invalid(
            "invalid UMAP reference, query, or transform options",
        ));
    }
    let (a, b) = curve_parameters(config.min_dist, config.spread)?;
    let rank = ranks(reference_ids);
    let mut by_rank: Vec<_> = (0..coordinates.len()).collect();
    by_rank.sort_unstable_by_key(|&i| rank[i]);
    query
        .iter()
        .zip(query_ids)
        .map(|(query, id)| {
            let near = nearest(query, reference, &rank, config.neighbors);
            let near: Vec<_> = near.iter().map(|n| (n.index, n.distance)).collect();
            optimize(&near, coordinates, &by_rank, id, (a, b), &config)
        })
        .collect()
}

/// Project one query cell given its sorted Euclidean reference neighbors.
#[cfg(test)]
pub(crate) fn project_neighbors(
    neighbors: &[(usize, f64)],
    coordinates: &[[f64; 2]],
    id: &str,
    config: ProjectionConfig,
    curve: (f64, f64),
) -> Result<[f64; 2]> {
    if neighbors.is_empty()
        || config.epochs == 0
        || neighbors
            .iter()
            .any(|&(i, d)| i >= coordinates.len() || !d.is_finite() || d < 0.0)
    {
        return Err(Error::invalid("invalid fixed-reference UMAP neighbors"));
    }
    optimize(neighbors, coordinates, &[], id, curve, &config)
}

fn optimize(
    near: &[(usize, f64)],
    coordinates: &[[f64; 2]],
    by_rank: &[usize],
    id: &str,
    (a, b): (f64, f64),
    config: &ProjectionConfig,
) -> Result<[f64; 2]> {
    let rho = near.iter().find(|x| x.1 > 0.0).map_or(0.0, |x| x.1);
    let target = (near.len() as f64).log2();
    let distances: Vec<_> = near.iter().map(|n| (n.1 - rho).max(0.0)).collect();
    let bound = distances.iter().copied().fold(0.0_f64, f64::max);
    let mut left = 0.0;
    let mut right = bound * near.len() as f64;
    for _ in 0..48 {
        let mid = (left + right) * 0.5;
        let mass = distances.iter().map(|&d| membership(d, mid)).sum::<f64>();
        if mass < target {
            left = mid;
        } else {
            right = mid;
        }
    }
    let probabilities: Vec<_> = distances
        .iter()
        .map(|&d| membership(d, right.max(bound * 1e-3)))
        .collect();
    let mass = probabilities.iter().sum::<f64>();
    let mut point = [0.0; 2];
    for (neighbor, &weight) in near.iter().zip(&probabilities) {
        for (value, target) in point.iter_mut().zip(coordinates[neighbor.0]) {
            *value += target * weight / mass;
        }
    }
    let seed = id.bytes().fold(config.seed ^ 0xcbf29ce484222325, |s, c| {
        (s ^ u64::from(c)).wrapping_mul(0x100000001b3)
    });
    let mut rng = StdRng::seed_from_u64(seed);
    for epoch in 0..config.epochs {
        let rate = 0.25 * (1.0 - epoch as f64 / config.epochs as f64);
        for (neighbor, probability) in near.iter().zip(&probabilities) {
            if rng.r#gen::<f64>() >= *probability {
                continue;
            }
            move_toward(&mut point, coordinates[neighbor.0], a, b, rate, true);
            for _ in 0..5 {
                let rank = rng.gen_range(0..coordinates.len());
                let index = by_rank.get(rank).copied().unwrap_or(rank);
                if index != neighbor.0 {
                    move_toward(&mut point, coordinates[index], a, b, rate, false);
                }
            }
        }
    }
    if point.iter().any(|v| !v.is_finite()) {
        return Err(Error::invalid("reference UMAP transform diverged"));
    }
    Ok(point)
}

fn membership(distance: f64, scale: f64) -> f64 {
    if distance == 0.0 {
        1.0
    } else {
        (-distance / scale).exp()
    }
}

fn move_toward(point: &mut [f64; 2], other: [f64; 2], a: f64, b: f64, rate: f64, attract: bool) {
    let delta = [point[0] - other[0], point[1] - other[1]];
    let r2 = delta[0].powi(2) + delta[1].powi(2);
    if r2 == 0.0 {
        return;
    }
    let power = a * r2.powf(b);
    let coefficient = if attract {
        -2.0 * b * (1.0 - 1.0 / (1.0 + power)) / r2
    } else {
        2.0 * b / ((0.001 + r2) * (1.0 + power))
    };
    for (value, difference) in point.iter_mut().zip(delta) {
        *value += (coefficient * difference).clamp(-4.0, 4.0) * rate;
    }
}

pub(super) fn fit_reference(reference: &[Vec<f64>], args: &Args) -> Result<Vec<[f64; 2]>> {
    use crate::{
        embedding::{
            Initialization,
            umap::{self, UmapConfig},
        },
        neighbors::NeighborConfig,
    };
    let points: Vec<_> = reference.iter().flatten().map(|&v| v as f32).collect();
    let config = UmapConfig {
        n_neighbors: args.umap_neighbors,
        min_dist: args.umap_min_dist,
        spread: args.umap_spread,
        seed: args.seed,
        memory_budget_bytes: args.memory_mib.saturating_mul(1024 * 1024),
        ..Default::default()
    };
    let neighbors = NeighborConfig {
        memory_budget_bytes: config.memory_budget_bytes,
        ..Default::default()
    };
    let fitted = umap::fit_points(
        &points,
        reference.len(),
        reference[0].len(),
        &neighbors,
        &config,
        Initialization::Spectral,
    )?;
    Ok(fitted
        .embedding
        .coordinates
        .as_chunks::<2>()
        .0
        .iter()
        .map(|pair| [pair[0] as f64, pair[1] as f64])
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_reference_transform_optimizes_beyond_the_neighbor_average() {
        let coordinates = [[-2., 0.], [2., 0.], [0., -3.]];
        let config = ProjectionConfig {
            neighbors: 2,
            min_dist: 0.3,
            spread: 1.0,
            epochs: 30,
            seed: 42,
        };
        let curve = curve_parameters(config.min_dist, config.spread).unwrap();
        let x =
            project_neighbors(&[(0, 1.), (1, 1.)], &coordinates, "query", config, curve).unwrap();
        assert!(x[1] > 0.0);
        assert_eq!(coordinates, [[-2., 0.], [2., 0.], [0., -3.]]);
    }
}
