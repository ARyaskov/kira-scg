//! Multilevel modularity and constant Potts community detection.
pub(crate) mod consensus;
use std::collections::BTreeMap;

use rand::{RngExt, SeedableRng, seq::SliceRandom};
use serde::{Deserialize, Serialize};

use crate::graph::WeightedGraph;
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum ClusterMethod {
    #[default]
    Louvain,
    /// Seurat 6 serial modularity optimizer (algorithm 1, before singleton grouping).
    SeuratLouvain,
    Leiden,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum Objective {
    #[default]
    Modularity,
    ConstantPotts,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ClusteringConfig {
    pub method: ClusterMethod,
    pub objective: Objective,
    pub resolution: f64,
    pub random_starts: usize,
    pub seed: u64,
    pub max_passes: usize,
    pub max_levels: usize,
    /// Maximum passes through the complete hierarchy in Seurat Louvain.
    pub louvain_iterations: usize,
    /// Number of repeated Leiden iterations on the original graph.
    pub leiden_iterations: usize,
    /// Tolerance for local gains in undirected edge-weight units.
    pub tolerance: f64,
    /// Leiden merge selection temperature. Zero chooses the largest gain.
    pub refinement_randomness: f64,
}

impl Default for ClusteringConfig {
    fn default() -> Self {
        Self {
            method: ClusterMethod::Louvain,
            objective: Objective::Modularity,
            resolution: 1.0,
            random_starts: 1,
            seed: 42,
            max_passes: 100,
            max_levels: 32,
            louvain_iterations: 10,
            leiden_iterations: 4,
            tolerance: 1e-12,
            refinement_randomness: 0.01,
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct ClusteringResult {
    pub memberships: Vec<u32>,
    pub cluster_sizes: Vec<usize>,
    pub modularity: f64,
    pub objective_value: f64,
    pub resolution: f64,
    pub seed: u64,
    pub iterations: usize,
    pub levels: usize,
    pub converged: bool,
    pub starts: Vec<StartDiagnostics>,
    /// Zero-based index of the returned start.
    pub selected_start: usize,
    /// Mean adjusted Rand agreement of each start with the QC perturbations.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mean_agreement: Option<Vec<f64>>,
}

#[derive(Clone, Debug, Serialize)]
pub struct StartDiagnostics {
    pub seed: u64,
    pub modularity: f64,
    pub objective_value: f64,
    pub iterations: usize,
    pub levels: usize,
    pub converged: bool,
}

struct Level {
    offsets: Vec<usize>,
    indices: Vec<u32>,
    weights: Vec<f64>,
    degree: Vec<f64>,
    mass: Vec<f64>,
}

impl Level {
    fn first(graph: &WeightedGraph) -> Self {
        let degree = (0..graph.n_nodes())
            .map(|row| graph.row(row).1.iter().map(|&w| f64::from(w)).sum())
            .collect();
        Self {
            offsets: graph.offsets().iter().map(|&x| x as usize).collect(),
            indices: graph.indices().to_vec(),
            weights: graph.weights().iter().copied().map(f64::from).collect(),
            degree,
            mass: vec![1.0; graph.n_nodes()],
        }
    }

    // Seurat imports only the strict lower triangle of the original SNN.
    // Coarsened internal edges still contribute to degree at later levels.
    fn exclude_diagonal(&mut self) {
        for i in 0..self.degree.len() {
            let span = self.offsets[i]..self.offsets[i + 1];
            if let Ok(j) = self.indices[span.clone()].binary_search(&(i as u32)) {
                self.weights[span.start + j] = 0.;
                self.degree[i] = self.weights[span].iter().sum();
            }
        }
    }

    fn row(&self, node: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let span = self.offsets[node]..self.offsets[node + 1];
        self.indices[span.clone()]
            .iter()
            .zip(&self.weights[span])
            .map(|(&idx, &weight)| (idx as usize, weight))
    }

    fn aggregate(&self, labels: &[usize], count: usize) -> Self {
        let mut nodes = vec![Vec::new(); count];
        let mut degree = vec![0.0; count];
        let mut mass = vec![0.0; count];
        for (node, &group) in labels.iter().enumerate() {
            nodes[group].push(node);
            degree[group] += self.degree[node];
            mass[group] += self.mass[node];
        }
        let mut offsets = Vec::with_capacity(count + 1);
        let mut indices = Vec::new();
        let mut weights = Vec::new();
        offsets.push(0);
        for nodes in nodes {
            let mut row = BTreeMap::<usize, f64>::new();
            for node in nodes {
                for (neighbor, w) in self.row(node) {
                    if w > 0.0 {
                        *row.entry(labels[neighbor]).or_default() += w;
                    }
                }
            }
            for (column, value) in row {
                indices.push(column as u32);
                weights.push(value);
            }
            offsets.push(indices.len());
        }
        Self {
            offsets,
            indices,
            weights,
            degree,
            mass,
        }
    }
}

/// Modularity using the sum of adjacency weights as the denominator. A
/// stored diagonal contributes its weight once to the row degree; aggregated
/// diagonals contain both original orientations of internal non-loop edges.
pub fn modularity(graph: &WeightedGraph, labels: &[u32], resolution: f64) -> Result<f64> {
    if labels.len() != graph.n_nodes()
        || !resolution.is_finite()
        || resolution < 0.0
        || !graph.is_symmetric()
    {
        return Err(Error::invalid(
            "modularity requires aligned labels, a finite nonnegative resolution and symmetric weights",
        ));
    }
    let level = Level::first(graph);
    let labels = normalize_external(labels);
    let value = score(&level, &labels, Objective::Modularity, resolution);
    if !value.is_finite() {
        return Err(Error::invalid("modularity overflows at this resolution"));
    }
    Ok(value)
}

fn normalize_external(input: &[u32]) -> Vec<usize> {
    let mut map = BTreeMap::new();
    input
        .iter()
        .map(|&label| {
            let next = map.len();
            *map.entry(label).or_insert(next)
        })
        .collect()
}

fn compact(labels: &mut [usize], max: usize) -> usize {
    let mut map = vec![usize::MAX; max];
    let mut count = 0;
    for label in labels {
        if map[*label] == usize::MAX {
            map[*label] = count;
            count += 1;
        }
        *label = map[*label];
    }
    count
}

fn score(level: &Level, labels: &[usize], objective: Objective, resolution: f64) -> f64 {
    let total: f64 = level.degree.iter().sum();
    let mut volumes = vec![0.0; level.mass.len()];
    let mut internal = 0.0;
    let attr = if objective == Objective::Modularity {
        &level.degree
    } else {
        &level.mass
    };
    for (i, &group) in labels.iter().enumerate() {
        volumes[group] += attr[i];
        for (neighbor, weight) in level.row(i) {
            if labels[neighbor] == group {
                internal += weight;
            }
        }
    }
    match objective {
        Objective::Modularity if total > 0.0 => {
            internal / total - resolution * volumes.iter().map(|w| (w / total).powi(2)).sum::<f64>()
        }
        Objective::Modularity => 0.0,
        Objective::ConstantPotts => {
            0.5 * internal - resolution * volumes.iter().map(|w| 0.5 * w * (w - 1.0)).sum::<f64>()
        }
    }
}

pub fn cluster(
    graph: &WeightedGraph,
    cfg: &ClusteringConfig,
    initial: Option<&[u32]>,
) -> Result<ClusteringResult> {
    cluster_with_selection(graph, cfg, initial, None)
}

/// Score full-graph starts against independent QC perturbations when requested.
pub(crate) fn cluster_with_selection(
    graph: &WeightedGraph,
    cfg: &ClusteringConfig,
    initial: Option<&[u32]>,
    mut stability: Option<&mut consensus::Stability>,
) -> Result<ClusteringResult> {
    if !graph.is_symmetric() {
        return Err(Error::invalid(
            "clustering requires symmetric graph weights",
        ));
    }
    let n = graph.n_nodes();
    if initial.is_some_and(|labels| labels.len() != n)
        || !cfg.resolution.is_finite()
        || cfg.resolution < 0.0
        || !cfg.tolerance.is_finite()
        || cfg.tolerance < 0.0
        || !cfg.refinement_randomness.is_finite()
        || cfg.refinement_randomness < 0.0
        || cfg.random_starts == 0
        || cfg.max_passes == 0
        || cfg.max_levels == 0
        || cfg.leiden_iterations == 0
    {
        return Err(Error::invalid(
            "invalid clustering parameters or initial memberships",
        ));
    }
    let serial = cfg.method == ClusterMethod::SeuratLouvain;
    if serial
        && (cfg.objective != Objective::Modularity
            || cfg.louvain_iterations == 0
            || n > i32::MAX as usize)
    {
        return Err(Error::invalid(
            "Seurat Louvain needs modularity, positive iterations and at most i32::MAX nodes",
        ));
    }
    let mut original = Level::first(graph);
    if serial {
        original.exclude_diagonal();
    }
    let total: f64 = if serial {
        original.weights.iter().sum()
    } else {
        original.degree.iter().sum()
    };
    let initial = initial.map_or_else(|| (0..n).collect(), normalize_external);
    let gamma = match cfg.objective {
        Objective::Modularity if total > 0.0 => cfg.resolution / total,
        Objective::Modularity => 0.0,
        Objective::ConstantPotts => cfg.resolution,
    };
    let max_attribute = if cfg.objective == Objective::Modularity {
        total
    } else {
        n as f64
    };
    if !gamma.is_finite() || !(gamma * max_attribute * max_attribute).is_finite() {
        return Err(Error::invalid(
            "clustering resolution exceeds the numerical range for this graph",
        ));
    }

    let mut starts = Vec::new();
    starts
        .try_reserve_exact(cfg.random_starts)
        .map_err(|_| Error::invalid("cannot allocate clustering start diagnostics"))?;
    let mut best: Option<(Vec<usize>, usize)> = None;
    let mut mean_agreement = stability.as_ref().map(|_| Vec::new());
    if let Some(values) = &mut mean_agreement {
        values
            .try_reserve_exact(cfg.random_starts)
            .map_err(|_| Error::invalid("cannot allocate stability diagnostics"))?;
    }
    let mut schedule = serial.then(|| SerialSchedule::new(cfg.seed));
    for start in 0..cfg.random_starts {
        let seed = if serial {
            cfg.seed
        } else {
            cfg.seed.wrapping_add(start as u64)
        };
        let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
        let mut labels = initial.clone();
        let mut passes = 0;
        let mut levels = 0;
        let mut converged = false;
        if cfg.method == ClusterMethod::Leiden {
            split_disconnected(&original, &mut labels);
        }
        let repeats = match cfg.method {
            ClusterMethod::Louvain => 1,
            ClusterMethod::SeuratLouvain => cfg.louvain_iterations,
            ClusterMethod::Leiden => cfg.leiden_iterations,
        };
        for iteration in 0..repeats {
            let run = hierarchy(
                &original,
                labels.clone(),
                gamma,
                cfg,
                &mut rng,
                schedule.as_mut(),
            );
            passes += run.passes;
            levels += run.levels;
            converged =
                run.converged && (cfg.method == ClusterMethod::Louvain || run.labels == labels);
            labels = run.labels;
            if converged || iteration + 1 == repeats {
                break;
            }
        }
        let summary = StartDiagnostics {
            seed,
            modularity: score(&original, &labels, Objective::Modularity, cfg.resolution),
            objective_value: score(&original, &labels, cfg.objective, cfg.resolution),
            iterations: passes,
            levels,
            converged,
        };
        if let (Some(probes), Some(values)) = (&mut stability, &mut mean_agreement) {
            values.push(probes.agreement(&labels));
        }
        if best.as_ref().is_none_or(|(previous, index)| {
            if let Some(values) = &mean_agreement
                && values[start] != values[*index]
            {
                return values[start] > values[*index];
            }
            let result: &StartDiagnostics = &starts[*index];
            summary.objective_value > result.objective_value
                || (!serial
                    && summary.objective_value == result.objective_value
                    && labels < *previous)
        }) {
            best = Some((labels, start));
        }
        starts.push(summary);
    }
    let (labels, selected_start) = best.expect("at least one start was validated");
    let summary = &starts[selected_start];
    let mut cluster_sizes = vec![0; labels.iter().copied().max().map_or(0, |i| i + 1)];
    for &label in &labels {
        cluster_sizes[label] += 1;
    }
    Ok(ClusteringResult {
        memberships: labels.into_iter().map(|label| label as u32).collect(),
        cluster_sizes,
        modularity: summary.modularity,
        objective_value: summary.objective_value,
        resolution: cfg.resolution,
        seed: summary.seed,
        iterations: summary.iterations,
        levels: summary.levels,
        converged: summary.converged,
        starts,
        selected_start,
        mean_agreement,
    })
}

/// Java-compatible 48-bit stream and full-range swaps used by Seurat's
/// serial optimizer. One stream spans all restarts, levels and iterations.
struct SerialSchedule(u64);

impl SerialSchedule {
    const MULTIPLIER: u64 = 0x5deece66d;
    const MASK: u64 = (1 << 48) - 1;

    fn new(seed: u64) -> Self {
        Self((seed ^ Self::MULTIPLIER) & Self::MASK)
    }

    fn index(&mut self, bound: usize) -> usize {
        let bound = bound as u64;
        loop {
            self.0 = self.0.wrapping_mul(Self::MULTIPLIER).wrapping_add(11) & Self::MASK;
            let bits = self.0 >> 17;
            if bound.is_power_of_two() {
                return ((bound * bits) >> 31) as usize;
            }
            let index = bits % bound;
            if bits - index + bound <= 1 << 31 {
                return index as usize;
            }
        }
    }
}

// The next level's node indices determine its seeded traversal. Preserve
// cluster ID order instead of renumbering by first occurrence.
fn compact_ordered(labels: &mut [usize], max: usize) -> usize {
    let mut map = vec![usize::MAX; max];
    for &label in labels.iter() {
        map[label] = 0;
    }
    let mut next = 0;
    for label in &mut map {
        if *label != usize::MAX {
            *label = next;
            next += 1;
        }
    }
    for label in labels {
        *label = map[*label];
    }
    next
}

struct HierarchyResult {
    labels: Vec<usize>,
    passes: usize,
    levels: usize,
    converged: bool,
}

fn hierarchy(
    original: &Level,
    mut partition: Vec<usize>,
    gamma: f64,
    cfg: &ClusteringConfig,
    rng: &mut impl RngExt,
    mut schedule: Option<&mut SerialSchedule>,
) -> HierarchyResult {
    let n = partition.len();
    let mut membership: Vec<_> = (0..n).collect();
    let mut labels = partition.clone();
    let mut aggregated = None;
    let mut count = n;
    let mut passes = 0;
    let mut levels = 0;
    let mut converged = false;
    let mut local_converged = true;
    for _ in 0..cfg.max_levels {
        let graph = aggregated.as_ref().unwrap_or(original);
        let attributes = if cfg.objective == Objective::Modularity {
            &graph.degree
        } else {
            &graph.mass
        };
        let (used, settled) = local_move(
            graph,
            attributes,
            &mut partition,
            gamma,
            cfg,
            rng,
            schedule.as_deref_mut(),
        );
        local_converged &= settled;
        passes += used;
        levels += 1;
        let groups = if cfg.method == ClusterMethod::Leiden {
            split_disconnected(graph, &mut partition)
        } else if schedule.is_some() {
            compact_ordered(&mut partition, count)
        } else {
            compact(&mut partition, count)
        };
        for (label, &node) in labels.iter_mut().zip(&membership) {
            *label = partition[node];
        }
        if schedule.is_none() {
            compact(&mut labels, count);
        }
        let mut refined = if cfg.method == ClusterMethod::Leiden {
            refine(graph, attributes, &partition, gamma, cfg, rng)
        } else {
            partition.clone()
        };
        let next_count = if cfg.method == ClusterMethod::Leiden {
            compact(&mut refined, count)
        } else {
            groups
        };
        if next_count == count {
            converged = local_converged;
            break;
        }
        let mut inherited = vec![0; next_count];
        for (node, &subgroup) in refined.iter().enumerate() {
            inherited[subgroup] = partition[node];
        }
        for node in &mut membership {
            *node = refined[*node];
        }
        aggregated = Some(graph.aggregate(&refined, next_count));
        partition = inherited;
        count = next_count;
    }
    HierarchyResult {
        labels,
        passes,
        levels,
        converged,
    }
}

fn volumes(labels: &[usize], attr: &[f64]) -> Vec<f64> {
    let mut total = vec![0.0; labels.len()];
    for (&group, &value) in labels.iter().zip(attr) {
        total[group] += value;
    }
    total
}

fn local_move(
    graph: &Level,
    attr: &[f64],
    labels: &mut [usize],
    gamma: f64,
    cfg: &ClusteringConfig,
    rng: &mut impl RngExt,
    schedule: Option<&mut SerialSchedule>,
) -> (usize, bool) {
    let n = labels.len();
    let mut total = volumes(labels, attr);
    let mut size = vec![0usize; n];
    for &label in labels.iter() {
        size[label] += 1;
    }
    let mut empty: Vec<_> = (0..n).filter(|&id| size[id] == 0).collect();
    let mut order: Vec<_> = (0..n).collect();
    let mut adjacent = vec![0.0; n];
    let mut touched = Vec::new();
    let serial = schedule.is_some();
    if let Some(stream) = schedule {
        if n <= 1 {
            return (0, true);
        }
        for i in 0..n {
            order.swap(i, stream.index(n));
        }
    }
    let mut stable = 0;
    for pass in 1..=cfg.max_passes {
        if !serial {
            order.shuffle(rng);
        }
        let mut moves = 0;
        for &node in &order {
            let prior = labels[node];
            for (neighbor, weight) in graph.row(node) {
                if neighbor == node || weight <= 0.0 {
                    continue;
                }
                let group = labels[neighbor];
                if adjacent[group] == 0.0 {
                    touched.push(group);
                }
                adjacent[group] += weight;
            }
            size[prior] -= 1;
            total[prior] -= attr[node];
            if size[prior] == 0 {
                total[prior] = 0.0;
                empty.push(prior);
            }
            let quality = |group: usize| {
                let penalty = if serial {
                    attr[node] * total[group] * gamma
                } else {
                    gamma * attr[node] * total[group]
                };
                adjacent[group] - penalty
            };
            let mut best = prior;
            let stay = quality(prior);
            let mut best_quality = stay;
            for target in touched.iter().copied().chain(empty.last().copied()) {
                let value = quality(target);
                if value > best_quality
                    || (serial && value == best_quality && value > 0. && target < best)
                {
                    best = target;
                    best_quality = value;
                }
            }
            if serial && best_quality <= 0. {
                // The vertex can always reclaim an unused singleton.
                best = *empty.last().expect("a removed vertex leaves a free label");
            } else if !serial && best_quality - stay <= cfg.tolerance {
                best = prior;
            }
            if size[best] == 0 {
                debug_assert_eq!(empty.last(), Some(&best));
                empty.pop();
            }
            labels[node] = best;
            size[best] += 1;
            total[best] += attr[node];
            moves += usize::from(best != prior);
            for group in touched.drain(..) {
                adjacent[group] = 0.0;
            }
            if serial {
                stable = if best == prior { stable + 1 } else { 1 };
                if stable == n {
                    return (pass, true);
                }
            }
        }
        if moves == 0 {
            return (pass, true);
        }
    }
    (cfg.max_passes, false)
}

fn split_disconnected(graph: &Level, labels: &mut [usize]) -> usize {
    let mut components = vec![usize::MAX; labels.len()];
    let mut stack = Vec::new();
    let mut count = 0;
    for node in 0..labels.len() {
        if components[node] != usize::MAX {
            continue;
        }
        stack.push(node);
        components[node] = count;
        while let Some(current) = stack.pop() {
            for (adjacent, weight) in graph.row(current) {
                if weight > 0.0
                    && labels[adjacent] == labels[node]
                    && components[adjacent] == usize::MAX
                {
                    components[adjacent] = count;
                    stack.push(adjacent);
                }
            }
        }
        count += 1;
    }
    labels.copy_from_slice(&components);
    count
}

fn refine(
    graph: &Level,
    attr: &[f64],
    parent: &[usize],
    gamma: f64,
    cfg: &ClusteringConfig,
    rng: &mut impl RngExt,
) -> Vec<usize> {
    let n = parent.len();
    let parent_volume = volumes(parent, attr);
    let mut groups: Vec<_> = (0..n).collect();
    let mut size = vec![1; n];
    let mut totals = attr.to_vec();
    let mut boundary: Vec<f64> = (0..n)
        .map(|node| {
            graph
                .row(node)
                .filter(|&(neighbor, _)| node != neighbor && parent[node] == parent[neighbor])
                .map(|(_, weight)| weight)
                .sum()
        })
        .collect();
    let mut order: Vec<_> = (0..n).collect();
    order.shuffle(rng);
    let mut adjacent = vec![0.0; n];
    let mut touched = Vec::new();
    let mut candidates = Vec::<(usize, f64)>::new();
    for node in order {
        let full = parent_volume[parent[node]];
        if size[groups[node]] != 1 || boundary[node] < gamma * attr[node] * (full - attr[node]) {
            continue;
        }
        for (neighbor, weight) in graph.row(node) {
            if neighbor == node || weight <= 0.0 || parent[neighbor] != parent[node] {
                continue;
            }
            let group = groups[neighbor];
            if adjacent[group] == 0.0 {
                touched.push(group);
            }
            adjacent[group] += weight;
        }
        candidates.clear();
        // Remaining singleton is a valid zero-gain refinement decision.
        candidates.push((node, 0.0));
        for group in touched.iter().copied() {
            if boundary[group] >= gamma * totals[group] * (full - totals[group]) {
                let gain = adjacent[group] - gamma * attr[node] * totals[group];
                if gain >= 0.0 {
                    candidates.push((group, gain));
                }
            }
        }
        let &(best, max_gain) = candidates
            .iter()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .expect("singleton candidate");
        let target = if cfg.refinement_randomness > 0.0 {
            let weight = |gain: f64| ((gain - max_gain) / cfg.refinement_randomness).exp();
            let total: f64 = candidates.iter().map(|&(_, gain)| weight(gain)).sum();
            let mut sample = rng.random_range(0.0..total);
            candidates
                .iter()
                .find_map(|&(group, gain)| {
                    sample -= weight(gain);
                    (sample < 0.0).then_some(group)
                })
                .unwrap_or(best)
        } else {
            best
        };
        if target != node {
            groups[node] = target;
            boundary[target] =
                (boundary[target] + boundary[node] - 2.0 * adjacent[target]).max(0.0);
            size[target] += 1;
            size[node] = 0;
            totals[target] += attr[node];
            totals[node] = 0.0;
        }
        for group in touched.drain(..) {
            adjacent[group] = 0.0;
        }
    }
    groups
}
