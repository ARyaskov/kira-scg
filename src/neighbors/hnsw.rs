//! A sequential, seeded hierarchical navigable small-world graph.
use std::{cmp::Reverse, collections::BinaryHeap};

use rand_hnsw_v1::{Rng, SeedableRng};

use super::{Candidate, NeighborConfig, Points, add_bytes, bounded_push, bytes, elements};
use crate::{Error, Result};

const MAX_LEVEL: usize = 32;

type Layers = Vec<Vec<u32>>;

pub(super) fn reserve_bytes(n: usize, cfg: &NeighborConfig) -> Result<usize> {
    if cfg.construction_degree < 2
        || cfg.construction_degree > u32::MAX as usize / 2
        || cfg.construction_effort < cfg.construction_degree
        || cfg.search_effort == 0
    {
        return Err(Error::invalid("invalid HNSW degree or effort"));
    }
    let mut rng = rand_hnsw_v1::rngs::StdRng::seed_from_u64(cfg.seed);
    let mut upper = 0usize;
    for _ in 0..n {
        upper = add_bytes(upper, level(&mut rng, cfg.construction_degree))?;
    }
    let degree = cfg.construction_degree;
    let slots = elements(add_bytes(elements(n, 2)?, upper)?, degree)?;
    let mut memory = bytes(slots, size_of::<u32>())?;
    memory = add_bytes(memory, bytes(add_bytes(n, upper)?, size_of::<Vec<u32>>())?)?;
    memory = add_bytes(memory, bytes(n, size_of::<Layers>())?)?;
    add_bytes(memory, workspace_bytes(n, cfg)?)
}

pub(super) fn workspace_bytes(n: usize, cfg: &NeighborConfig) -> Result<usize> {
    let maximum_degree = elements(cfg.construction_degree, 2)?;
    let ef = cfg
        .construction_effort
        .max(cfg.search_effort)
        .max(cfg.k.saturating_add(1))
        .min(n);
    let memory = bytes(n, size_of::<u32>() + size_of::<Candidate>())?;
    let memory = add_bytes(
        memory,
        bytes(
            add_bytes(ef, add_bytes(maximum_degree, 1)?)?,
            4 * size_of::<Candidate>(),
        )?,
    )?;
    Ok(memory)
}

pub(super) fn level(rng: &mut impl Rng, degree: usize) -> usize {
    (0..MAX_LEVEL)
        .take_while(|_| rng.gen_range(0..degree) == 0)
        .count()
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn v1_level_sequence_matches_rand_0_8_5() {
    let mut rng = rand_hnsw_v1::rngs::StdRng::seed_from_u64(71);
    let levels: [usize; 24] = std::array::from_fn(|_| level(&mut rng, 7));
    assert_eq!(
        levels,
        [
            0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0, 2
        ],
    );
}

struct SearchWorkspace {
    seen: Vec<u32>,
    epoch: u32,
    frontier: BinaryHeap<Reverse<Candidate>>,
    best: BinaryHeap<Candidate>,
}

impl SearchWorkspace {
    fn new(n: usize, ef: usize) -> Self {
        Self {
            seen: vec![0; n],
            epoch: 0,
            frontier: BinaryHeap::with_capacity(n),
            best: BinaryHeap::with_capacity(ef),
        }
    }

    fn search_layer(
        &mut self,
        points: &Points,
        graph: &[Layers],
        query: usize,
        entry: usize,
        level: usize,
        ef: usize,
    ) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.seen.fill(0);
            self.epoch = 1;
        }
        self.frontier.clear();
        self.best.clear();
        let start = points.candidate(query, entry);
        self.frontier.push(Reverse(start));
        self.best.push(start);
        self.seen[entry] = self.epoch;
        while let Some(Reverse(current)) = self.frontier.pop() {
            if self.best.len() >= ef && self.best.peek().is_some_and(|worst| current > *worst) {
                break;
            }
            for &next in &graph[current.id as usize][level] {
                let visited = &mut self.seen[next as usize];
                if *visited == self.epoch {
                    continue;
                }
                *visited = self.epoch;
                let item = points.candidate(query, next as usize);
                if self.best.len() < ef || self.best.peek().is_some_and(|worst| item < *worst) {
                    bounded_push(&mut self.best, ef, item);
                    self.frontier.push(Reverse(item));
                }
            }
        }
    }
}

fn greedy(points: &Points, graph: &[Layers], query: usize, entry: usize, level: usize) -> usize {
    let mut current = points.candidate(query, entry);
    loop {
        let best = graph[current.id as usize][level]
            .iter()
            .map(|&next| points.candidate(query, next as usize))
            .fold(current, Candidate::min);
        if current == best {
            return current.id as usize;
        }
        current = best;
    }
}

/// Keep candidates that offer directions different from the nearest chosen
/// neighbors. Fill any remaining slots with the closest rejected candidates.
fn select_links(points: &Points, candidates: &mut [Candidate], cap: usize, output: &mut Vec<u32>) {
    output.clear();
    candidates.sort_unstable();
    for c in candidates.iter() {
        if output
            .iter()
            .all(|&prior| points.pair(prior as usize, c.id as usize) >= c.distance)
        {
            output.push(c.id);
            if output.len() == cap {
                return;
            }
        }
    }
    for c in candidates {
        if !output.contains(&c.id) {
            output.push(c.id);
            if output.len() == cap {
                return;
            }
        }
    }
}

pub(super) struct Index {
    pub(super) graph: Vec<Layers>,
    pub(super) entry: usize,
    pub(super) top: usize,
}

impl Index {
    pub(super) fn allocated_bytes(&self) -> usize {
        self.graph.capacity() * size_of::<Layers>()
            + self
                .graph
                .iter()
                .map(|layers| {
                    layers.capacity() * size_of::<Vec<u32>>()
                        + layers
                            .iter()
                            .map(|links| links.capacity() * size_of::<u32>())
                            .sum::<usize>()
                })
                .sum::<usize>()
    }

    pub(super) fn build(points: &Points, n: usize, cfg: &NeighborConfig) -> Self {
        let mut rng = rand_hnsw_v1::rngs::StdRng::seed_from_u64(cfg.seed);
        let degree = cfg.construction_degree;
        let query_ef = cfg.search_effort.max(cfg.k.saturating_add(1)).min(n);
        let build_ef = cfg.construction_effort.min(n);
        let mut workspace = SearchWorkspace::new(n, query_ef.max(build_ef));
        let mut graph = Vec::<Layers>::with_capacity(n);
        let mut entry = 0usize;
        let mut top = 0usize;
        let mut candidates = Vec::with_capacity(build_ef.max(2 * degree + 1));
        for node in 0..n {
            let height = level(&mut rng, degree);
            graph.push(
                (0..=height)
                    .map(|layer| Vec::with_capacity(if layer == 0 { 2 * degree } else { degree }))
                    .collect(),
            );
            if node == 0 {
                top = height;
                continue;
            }
            let mut anchor = entry;
            for layer in (height + 1..=top).rev() {
                anchor = greedy(points, &graph, node, anchor, layer);
            }
            for layer in (0..=height.min(top)).rev() {
                workspace.search_layer(points, &graph, node, anchor, layer, build_ef);
                candidates.clear();
                candidates.extend(workspace.best.iter().copied());
                select_links(points, &mut candidates, degree, &mut graph[node][layer]);
                anchor = candidates[0].id as usize;
                let cap = if layer == 0 { 2 * degree } else { degree };
                for index in 0..graph[node][layer].len() {
                    let neighbor = graph[node][layer][index] as usize;
                    let links = &mut graph[neighbor][layer];
                    if links.len() < cap {
                        links.push(node as u32);
                    } else {
                        candidates.clear();
                        candidates.extend(
                            links
                                .iter()
                                .map(|&id| points.candidate(neighbor, id as usize)),
                        );
                        candidates.push(points.candidate(neighbor, node));
                        select_links(points, &mut candidates, cap, links);
                    }
                }
            }
            if height > top {
                entry = node;
                top = height;
            }
        }
        Self { graph, entry, top }
    }
    pub(super) fn query_all(
        &self,
        points: &Points,
        n: usize,
        cfg: &NeighborConfig,
        indices: &mut [u32],
        distances: &mut [f64],
    ) {
        let Self { graph, entry, top } = self;
        let query_ef = cfg.search_effort.max(cfg.k.saturating_add(1)).min(n);
        let mut workspace = SearchWorkspace::new(n, query_ef);
        let mut candidates = Vec::with_capacity(query_ef);
        for row in 0..n {
            let mut anchor = *entry;
            for layer in (1..=*top).rev() {
                anchor = greedy(points, graph, row, anchor, layer);
            }
            workspace.search_layer(points, graph, row, anchor, 0, query_ef);
            candidates.clear();
            candidates.extend(
                workspace
                    .best
                    .iter()
                    .copied()
                    .filter(|c| c.id as usize != row),
            );
            let k_other = cfg.k - usize::from(cfg.include_self);
            // A bounded search can encounter too few distinct vertices after link
            // pruning. Complete that row with the exact algorithm in this case.
            if candidates.len() < k_other {
                workspace.best.clear();
                for other in 0..n {
                    if row != other {
                        bounded_push(&mut workspace.best, k_other, points.candidate(row, other));
                    }
                }
                candidates.clear();
                candidates.extend(workspace.best.iter().copied());
            }
            candidates.sort_unstable();
            let start = row * cfg.k;
            if cfg.include_self {
                indices[start] = row as u32;
            }
            for (col, c) in candidates.iter().take(k_other).enumerate() {
                let position = start + col + usize::from(cfg.include_self);
                indices[position] = c.id;
                distances[position] = points.output_distance(c.distance);
            }
        }
    }
}
