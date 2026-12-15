//! Sparse weighted cell graphs with validated CSR storage.
use serde::Serialize;

use crate::neighbors::KnnGraph;
use crate::{Error, Result};

#[derive(Clone, Debug)]
pub struct WeightedGraph {
    offsets: Vec<u64>,
    indices: Vec<u32>,
    weights: Vec<f32>,
}

impl WeightedGraph {
    /// A square CSR matrix. Each row must have strictly increasing column IDs
    /// and finite nonnegative weights. Zero weights are allowed for distance
    /// graphs with coincident observations.
    pub fn new(offsets: Vec<u64>, indices: Vec<u32>, weights: Vec<f32>) -> Result<Self> {
        let Some(n) = offsets.len().checked_sub(1) else {
            return Err(Error::invalid("CSR requires at least one offset"));
        };
        if n > u32::MAX as usize
            || indices.len() != weights.len()
            || offsets[0] != 0
            || offsets[n] != indices.len() as u64
            || offsets.windows(2).any(|w| w[0] > w[1])
            || weights.iter().any(|w| !w.is_finite() || *w < 0.0)
        {
            return Err(Error::invalid(
                "invalid graph CSR dimensions, offsets, or weights",
            ));
        }
        for bounds in offsets.windows(2) {
            let indices = &indices[bounds[0] as usize..bounds[1] as usize];
            if indices.last().is_some_and(|&id| id as usize >= n)
                || indices.windows(2).any(|w| w[0] >= w[1])
            {
                return Err(Error::invalid(
                    "CSR row IDs must be distinct, ascending and in range",
                ));
            }
        }
        Ok(Self {
            offsets,
            indices,
            weights,
        })
    }

    pub fn n_nodes(&self) -> usize {
        self.offsets.len() - 1
    }
    pub fn offsets(&self) -> &[u64] {
        &self.offsets
    }
    pub fn indices(&self) -> &[u32] {
        &self.indices
    }
    pub fn weights(&self) -> &[f32] {
        &self.weights
    }

    /// Read one CSR row. Panics if `node >= self.n_nodes()`.
    pub fn row(&self, node: usize) -> (&[u32], &[f32]) {
        let range = self.offsets[node] as usize..self.offsets[node + 1] as usize;
        (&self.indices[range.clone()], &self.weights[range])
    }

    pub fn is_symmetric(&self) -> bool {
        (0..self.n_nodes()).all(|node| {
            let (ids, weights) = self.row(node);
            ids.iter().zip(weights).all(|(&adjacent, &weight)| {
                let (other_ids, other_weights) = self.row(adjacent as usize);
                other_ids
                    .binary_search(&(node as u32))
                    .is_ok_and(|at| other_weights[at] == weight)
            })
        })
    }

    pub fn diagnostics(&self) -> GraphDiagnostics {
        let n = self.n_nodes();
        let symmetric = self.is_symmetric();
        let mut sets: Vec<_> = (0..n).collect();
        let mut sizes = vec![1usize; n];
        let mut has_incident = vec![false; n];
        let mut degree = Vec::with_capacity(n);
        let mut weighted_degree = Vec::with_capacity(n);
        let mut components = n;
        let mut loops = 0;
        let mut undirected = 0;
        for node in 0..n {
            let (ids, weights) = self.row(node);
            degree.push(ids.len());
            weighted_degree.push(weights.iter().map(|&w| f64::from(w)).sum());
            for &adjacent in ids {
                let adjacent = adjacent as usize;
                if node == adjacent {
                    loops += 1;
                    undirected += 1;
                    continue;
                }
                has_incident[node] = true;
                has_incident[adjacent] = true;
                if node < adjacent
                    || (!symmetric && self.row(adjacent).0.binary_search(&(node as u32)).is_err())
                {
                    undirected += 1;
                }
                let a = find(&mut sets, node);
                let b = find(&mut sets, adjacent);
                if a != b {
                    if sizes[a] < sizes[b] {
                        sets[a] = b;
                        sizes[b] += sizes[a];
                    } else {
                        sets[b] = a;
                        sizes[a] += sizes[b];
                    }
                    components -= 1;
                }
            }
        }
        GraphDiagnostics {
            nodes: n,
            directed_edges: self.indices.len(),
            undirected_edges: undirected,
            self_loops: loops,
            isolated_nodes: has_incident.iter().filter(|&&incident| !incident).count(),
            weak_components: components,
            degree,
            weighted_degree,
            density: if n <= 1 {
                0.0
            } else {
                (self.indices.len() - loops) as f64 / (n as f64 * (n - 1) as f64)
            },
            symmetric,
        }
    }
}

fn find(sets: &mut [usize], mut node: usize) -> usize {
    while sets[node] != node {
        sets[node] = sets[sets[node]];
        node = sets[node];
    }
    node
}

#[derive(Clone, Debug, Serialize)]
pub struct GraphDiagnostics {
    pub nodes: usize,
    pub directed_edges: usize,
    pub undirected_edges: usize,
    pub self_loops: usize,
    pub isolated_nodes: usize,
    pub weak_components: usize,
    pub degree: Vec<usize>,
    pub weighted_degree: Vec<f64>,
    /// Directed edge fraction excluding loops.
    pub density: f64,
    pub symmetric: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Symmetrization {
    Directed,
    Union,
    Mutual,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KnnWeight {
    Unit,
    Distance,
}

/// Convert a ranked KNN table to sorted CSR. If both orientations are present
/// in an undirected distance graph, average their distances.
pub fn knn_graph(
    knn: &KnnGraph,
    sym: Symmetrization,
    weight: KnnWeight,
    include_self: bool,
    memory_budget_bytes: usize,
) -> Result<WeightedGraph> {
    let n = knn.n_nodes();
    let edges = knn.indices().len();
    let work = edges
        .checked_mul(64)
        .and_then(|x| x.checked_add(n.checked_mul(80)?))
        .ok_or_else(|| Error::invalid("KNN graph dimensions overflow"))?;
    if work > memory_budget_bytes {
        return Err(Error::invalid("KNN graph exceeds its memory budget"));
    }
    let mut rows: Vec<_> = (0..n).map(|_| Vec::with_capacity(knn.k())).collect();
    for (node, row) in rows.iter_mut().enumerate() {
        let (ids, distances) = knn.row(node);
        row.extend(
            ids.iter()
                .zip(distances)
                .filter_map(|(&adjacent, &distance)| {
                    (include_self || adjacent as usize != node).then_some((adjacent, distance))
                }),
        );
        row.sort_unstable_by_key(|edge| edge.0);
    }
    let incoming = if sym == Symmetrization::Union {
        let mut counts = vec![0usize; n];
        for row in &rows {
            for &(j, _) in row {
                counts[j as usize] += 1;
            }
        }
        let mut incoming: Vec<_> = counts.into_iter().map(Vec::with_capacity).collect();
        for (i, row) in rows.iter().enumerate() {
            for &(j, d) in row {
                incoming[j as usize].push((i as u32, d));
            }
        }
        incoming
    } else {
        Vec::new()
    };
    let mut offsets = Vec::with_capacity(n + 1);
    offsets.push(0);
    let edge_capacity = if sym == Symmetrization::Union {
        2 * edges
    } else {
        edges
    };
    let mut indices = Vec::with_capacity(edge_capacity);
    let mut weights = Vec::with_capacity(edge_capacity);
    for (i, row) in rows.iter().enumerate() {
        let extend_edge = |j, d: f64, indices: &mut Vec<u32>, weights: &mut Vec<f32>| {
            indices.push(j);
            weights.push(if weight == KnnWeight::Unit {
                1.0
            } else {
                d as f32
            });
        };
        match sym {
            Symmetrization::Directed => {
                for &(j, d) in row {
                    extend_edge(j, d, &mut indices, &mut weights);
                }
            }
            Symmetrization::Mutual => {
                for &(j, d) in row {
                    let reverse = &rows[j as usize];
                    if let Ok(at) = reverse.binary_search_by_key(&(i as u32), |edge| edge.0) {
                        extend_edge(j, d * 0.5 + reverse[at].1 * 0.5, &mut indices, &mut weights);
                    }
                }
            }
            Symmetrization::Union => {
                let mut outgoing = row.iter().copied().peekable();
                let mut reverse = incoming[i].iter().copied().peekable();
                while let Some((j, d)) = match (outgoing.peek(), reverse.peek()) {
                    (Some(&(a, x)), Some(&(b, y))) if a == b => {
                        outgoing.next();
                        reverse.next();
                        Some((a, x * 0.5 + y * 0.5))
                    }
                    (Some(&(a, _)), Some(&(b, _))) if a > b => reverse.next(),
                    (Some(_), _) => outgoing.next(),
                    _ => reverse.next(),
                } {
                    extend_edge(j, d, &mut indices, &mut weights);
                }
            }
        }
        offsets.push(indices.len() as u64);
    }
    WeightedGraph::new(offsets, indices, weights)
}

/// Build the exact Jaccard graph from the neighborhood incidence product.
pub fn snn(
    knn: &KnnGraph,
    prune: f64,
    include_self: bool,
    memory_budget_bytes: usize,
) -> Result<WeightedGraph> {
    Ok(snn_with_diagnostics(knn, prune, include_self, memory_budget_bytes)?.0)
}

/// Returns the graph and the number of directed nonempty overlaps rejected by
/// the pruning threshold. Diagonals omitted by policy are excluded.
pub fn snn_with_diagnostics(
    knn: &KnnGraph,
    prune: f64,
    include_self: bool,
    memory_budget_bytes: usize,
) -> Result<(WeightedGraph, u64)> {
    if !(0.0..=1.0).contains(&prune) {
        return Err(Error::invalid("SNN prune threshold must be in [0, 1]"));
    }
    let n = knn.n_nodes();
    let k = knn.k();
    let postings_len = knn.indices().len();
    let fixed = n
        .checked_add(1)
        .and_then(|n| n.checked_mul(32))
        .and_then(|work| work.checked_add(postings_len.checked_mul(4)?))
        .filter(|&work| work <= memory_budget_bytes)
        .ok_or_else(|| Error::invalid("SNN workspace exceeds its memory budget"))?;
    let mut postings_offsets = vec![0usize; n + 1];
    for &id in knn.indices() {
        postings_offsets[id as usize + 1] += 1;
    }
    for i in 0..n {
        postings_offsets[i + 1] += postings_offsets[i];
    }
    let mut postings = vec![0u32; postings_len];
    {
        let mut cursor = postings_offsets.clone();
        for node in 0..n {
            for &id in knn.row(node).0 {
                let at = &mut cursor[id as usize];
                postings[*at] = node as u32;
                *at += 1;
            }
        }
    }
    let mut workspace = Overlaps {
        counts: vec![0u32; n],
        touched: Vec::with_capacity(n),
        offsets: postings_offsets,
        postings,
        knn,
        include_self,
        prune,
    };
    let mut offsets = Vec::with_capacity(n + 1);
    offsets.push(0);
    let mut pruned = 0u64;
    let max_edges = ((memory_budget_bytes - fixed) / 8).min(isize::MAX as usize / 8);
    for row in 0..n {
        pruned += workspace.populate(row) as u64;
        let total = (offsets[row] as usize)
            .checked_add(workspace.touched.len())
            .filter(|&total| total <= max_edges)
            .ok_or_else(|| {
                Error::invalid(
                    "SNN output exceeds its memory budget; increase pruning or the budget",
                )
            })?;
        offsets.push(total as u64);
        workspace.reset();
    }
    let mut indices = Vec::with_capacity(offsets[n] as usize);
    let mut weights = Vec::with_capacity(offsets[n] as usize);
    for row in 0..n {
        workspace.populate(row);
        workspace.touched.sort_unstable();
        for &node in &workspace.touched {
            indices.push(node);
            weights.push(jaccard(workspace.counts[node as usize], k) as f32);
        }
        workspace.reset();
    }
    Ok((WeightedGraph::new(offsets, indices, weights)?, pruned))
}

fn jaccard(shared: u32, k: usize) -> f64 {
    let shared = f64::from(shared);
    shared / (2.0 * k as f64 - shared)
}

struct Overlaps<'a> {
    counts: Vec<u32>,
    touched: Vec<u32>,
    offsets: Vec<usize>,
    postings: Vec<u32>,
    knn: &'a KnnGraph,
    include_self: bool,
    prune: f64,
}

impl Overlaps<'_> {
    fn populate(&mut self, row: usize) -> usize {
        for &neighbor in self.knn.row(row).0 {
            let a = self.offsets[neighbor as usize];
            let b = self.offsets[neighbor as usize + 1];
            for &other in &self.postings[a..b] {
                if !self.include_self && other as usize == row {
                    continue;
                }
                let count = &mut self.counts[other as usize];
                if *count == 0 {
                    self.touched.push(other);
                }
                *count += 1;
            }
        }
        let before = self.touched.len();
        self.touched.retain(|&id| {
            let count = &mut self.counts[id as usize];
            let keep = jaccard(*count, self.knn.k()) >= self.prune;
            if !keep {
                *count = 0;
            }
            keep
        });
        before - self.touched.len()
    }

    fn reset(&mut self) {
        for node in self.touched.drain(..) {
            self.counts[node as usize] = 0;
        }
    }
}
