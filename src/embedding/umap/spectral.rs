use faer::{Mat, Side};
use rand::{RngExt, rngs::StdRng};

use crate::{Error, Result, graph::WeightedGraph};

use super::super::product;

fn width(dimensions: usize) -> usize {
    dimensions.saturating_mul(4).clamp(48, 256)
}

pub(super) fn workspace_bytes(n: usize, dimensions: usize) -> Result<usize> {
    let columns = n.min(width(dimensions));
    let vectors = product(n, 8 * (columns + 8))?;
    Ok(vectors.saturating_add(product(columns, columns * 96)?))
}

pub(super) fn initialize(
    graph: &WeightedGraph,
    dimensions: usize,
    rng: &mut StdRng,
) -> Result<Vec<f64>> {
    let n = graph.n_nodes();
    let mut output = vec![0.0; product(n, dimensions)?];
    let mut local_index = vec![usize::MAX; n];
    let mut seen = vec![false; n];
    let mut components = Vec::<Vec<usize>>::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut component = vec![start];
        seen[start] = true;
        let mut cursor = 0;
        while cursor < component.len() {
            let (indices, weights) = graph.row(component[cursor]);
            for (&neighbor, &weight) in indices.iter().zip(weights) {
                let neighbor = neighbor as usize;
                if weight > 0.0 && !seen[neighbor] {
                    seen[neighbor] = true;
                    component.push(neighbor);
                }
            }
            cursor += 1;
        }
        components.push(component);
    }
    let grid = (components.len() as f64).sqrt().ceil() as usize;
    for (id, component) in components.iter().enumerate() {
        for (row, &node) in component.iter().enumerate() {
            local_index[node] = row;
        }
        let rank = component.len().saturating_sub(1).min(dimensions);
        if rank > 0 {
            embed_component(
                graph,
                component,
                &local_index,
                rank,
                dimensions,
                &mut output,
                rng,
            )?;
        }
        for &node in component {
            output[node * dimensions] += 12.0 * (id % grid) as f64;
            if dimensions > 1 {
                output[node * dimensions + 1] += 12.0 * (id / grid) as f64;
            } else {
                output[node * dimensions] += 12.0 * (id / grid * grid) as f64;
            }
            for dim in 0..dimensions {
                output[node * dimensions + dim] += rng.random_range(-0.0001..0.0001);
            }
        }
    }
    Ok(output)
}

fn embed_component(
    graph: &WeightedGraph,
    component: &[usize],
    local: &[usize],
    rank: usize,
    dimensions: usize,
    output: &mut [f64],
    rng: &mut StdRng,
) -> Result<()> {
    let n = component.len();
    let inv_sqrt_degree: Vec<_> = component
        .iter()
        .map(|&node| {
            graph
                .row(node)
                .1
                .iter()
                .map(|&weight| f64::from(weight))
                .sum::<f64>()
                .sqrt()
                .recip()
        })
        .collect();
    let normalized = |row: usize, x: &[f64]| -> f64 {
        let (neighbors, weights) = graph.row(component[row]);
        inv_sqrt_degree[row]
            * neighbors
                .iter()
                .zip(weights)
                .filter(|&(_, &weight)| weight > 0.0)
                .map(|(&node, &weight)| {
                    let col = local[node as usize];
                    f64::from(weight) * inv_sqrt_degree[col] * x[col]
                })
                .sum::<f64>()
    };

    // Lanczos with full reorthogonalization. Deflate the Perron eigenvector to
    // obtain the nontrivial normalized Laplacian coordinates.
    let mut trivial: Vec<_> = inv_sqrt_degree
        .iter()
        .map(|degree| degree.recip())
        .collect();
    normalize(&mut trivial);
    let capacity = (n - 1).min(width(dimensions));
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(capacity);
    let mut diagonal = Vec::with_capacity(capacity);
    let mut off_diagonal = Vec::with_capacity(capacity);
    let mut vector: Vec<_> = (0..n).map(|_| rng.random_range(-1.0..1.0)).collect();
    subtract_projection(&mut vector, &trivial);
    normalize(&mut vector);
    for _ in 0..capacity {
        let mut applied: Vec<_> = (0..n).map(|row| normalized(row, &vector)).collect();
        diagonal.push(dot(&vector, &applied));
        basis.push(vector);
        for _ in 0..2 {
            subtract_projection(&mut applied, &trivial);
            for direction in &basis {
                subtract_projection(&mut applied, direction);
            }
        }
        let residual = normalize(&mut applied);
        if residual < 1e-11 {
            if basis.len() >= rank {
                break;
            }
            for value in &mut applied {
                *value = rng.random_range(-1.0..1.0);
            }
            subtract_projection(&mut applied, &trivial);
            for direction in &basis {
                subtract_projection(&mut applied, direction);
            }
            if normalize(&mut applied) < 1e-11 {
                break;
            }
            off_diagonal.push(0.0);
        } else {
            off_diagonal.push(residual);
        }
        vector = applied;
    }
    let krylov = basis.len();
    let projected = Mat::from_fn(krylov, krylov, |row, col| {
        if row == col {
            diagonal[row]
        } else if row.abs_diff(col) == 1 {
            off_diagonal[row.min(col)]
        } else {
            0.0
        }
    });
    let decomposition = projected
        .self_adjoint_eigen(Side::Lower)
        .map_err(|error| Error::linalg("umap:spectral", format!("{error:?}")))?;
    let mut order: Vec<_> = (0..krylov).collect();
    order.sort_unstable_by(|&i, &j| decomposition.S()[j].total_cmp(&decomposition.S()[i]));
    for (dim, &column) in order.iter().take(rank).enumerate() {
        let mut maximum = 0.0_f64;
        for (row, &node) in component.iter().enumerate() {
            let value = basis
                .iter()
                .enumerate()
                .map(|(index, direction)| decomposition.U()[(index, column)] * direction[row])
                .sum::<f64>();
            output[node * dimensions + dim] = value;
            maximum = maximum.max(value.abs());
        }
        if maximum > 0.0 {
            for &node in component {
                output[node * dimensions + dim] *= 5.0 / maximum;
            }
        }
    }
    Ok(())
}

fn dot(left: &[f64], right: &[f64]) -> f64 {
    left.iter()
        .zip(right)
        .map(|(left, right)| left * right)
        .sum()
}

fn normalize(vector: &mut [f64]) -> f64 {
    let norm = dot(vector, vector).sqrt();
    if norm > 0.0 {
        for value in vector {
            *value /= norm;
        }
    }
    norm
}

fn subtract_projection(out: &mut [f64], direction: &[f64]) {
    let projection = dot(out, direction);
    for (value, &basis) in out.iter_mut().zip(direction) {
        *value -= projection * basis;
    }
}
