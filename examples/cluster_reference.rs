//! Accept a graph on stdin and return native clustering for a reference test.
use std::io;

use kira_scg::{
    Error,
    clustering::{ClusteringConfig, cluster},
    graph::WeightedGraph,
};
use serde::Deserialize;

#[derive(Deserialize)]
struct Input {
    nodes: usize,
    edges: Vec<(u32, u32, f32)>,
    configs: Vec<ClusteringConfig>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let Input {
        nodes,
        edges,
        configs,
    } = serde_json::from_reader(io::stdin().lock())?;
    let mut adjacency = vec![Vec::new(); nodes];
    for (a, b, weight) in edges {
        let a_len = a as usize;
        let b_len = b as usize;
        if a_len >= nodes || b_len >= nodes {
            return Err(Error::invalid("reference edge endpoint is out of range").into());
        }
        adjacency[a_len].push((b, if a == b { 2.0 * weight } else { weight }));
        if a != b {
            adjacency[b_len].push((a, weight));
        }
    }
    let mut offsets = Vec::with_capacity(nodes + 1);
    let mut indices = Vec::new();
    let mut weights = Vec::new();
    offsets.push(0);
    for row in &mut adjacency {
        row.sort_unstable_by_key(|edge| edge.0);
        for (vertex, weight) in row.drain(..) {
            indices.push(vertex);
            weights.push(weight);
        }
        offsets.push(indices.len() as u64);
    }
    let graph = WeightedGraph::new(offsets, indices, weights)?;
    let output: Vec<_> = configs
        .iter()
        .map(|config| cluster(&graph, config, None))
        .collect::<kira_scg::Result<_>>()?;
    serde_json::to_writer(io::stdout().lock(), &output)?;
    Ok(())
}
