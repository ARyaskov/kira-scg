//! Deterministic exact and approximate nearest-neighbor search.
use std::{cmp::Ordering, collections::BinaryHeap, path::Path};

use serde::{Deserialize, Serialize};

use crate::{Error, Result};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum Metric {
    #[default]
    Euclidean,
    SquaredEuclidean,
    Cosine,
    Manhattan,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum NeighborMethod {
    #[default]
    Exact,
    Approximate,
    Auto,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct NeighborConfig {
    pub k: usize,
    /// Zero-based column indices. An empty list selects every column.
    pub dimensions: Vec<usize>,
    pub metric: Metric,
    /// Include the query itself even when another cell has identical coordinates.
    pub include_self: bool,
    pub l2_normalize: bool,
    pub block_size: usize,
    /// Covers numeric buffers allocated by the search, excluding the caller's input.
    pub memory_budget_bytes: usize,
    pub method: NeighborMethod,
    pub seed: u64,
    /// Auto selects exact below this cell count and approximate at or above it.
    pub auto_threshold: usize,
    /// Maximum regular degree per layer of the HNSW index. Layer zero uses twice this value.
    pub construction_degree: usize,
    pub construction_effort: usize,
    pub search_effort: usize,
}

impl Default for NeighborConfig {
    fn default() -> Self {
        Self {
            k: 20,
            dimensions: Vec::new(),
            metric: Metric::Euclidean,
            include_self: false,
            l2_normalize: false,
            block_size: 256,
            memory_budget_bytes: 512 * 1024 * 1024,
            method: NeighborMethod::Exact,
            seed: 42,
            auto_threshold: 100_000,
            construction_degree: 24,
            construction_effort: 128,
            search_effort: 128,
        }
    }
}

pub struct KnnGraph {
    n: usize,
    k: usize,
    indices: Vec<u32>,
    distances: Vec<f64>,
    method: NeighborMethod,
    metric: Metric,
}

impl KnnGraph {
    /// Construct ranked precomputed neighbors. Rows must have distinct indices
    /// and nondecreasing distances. A forced self-neighbor can precede equal ties.
    pub fn new(
        n: usize,
        k: usize,
        indices: Vec<u32>,
        distances: Vec<f64>,
        metric: Metric,
    ) -> Result<Self> {
        if n > u32::MAX as usize
            || k > n
            || n.checked_mul(k) != Some(indices.len())
            || distances.len() != indices.len()
            || (n > 0 && k == 0)
        {
            return Err(Error::invalid("invalid precomputed neighbor dimensions"));
        }
        let mut seen = vec![usize::MAX; n];
        for row in 0..n {
            let range = row * k..(row + 1) * k;
            let d = &distances[range.clone()];
            if d.iter().any(|v| !v.is_finite() || *v < 0.0) || d.windows(2).any(|w| w[0] > w[1]) {
                return Err(Error::invalid(
                    "neighbor distances must be finite, nonnegative and sorted",
                ));
            }
            for &idx in &indices[range] {
                let Some(marker) = seen.get_mut(idx as usize) else {
                    return Err(Error::invalid(
                        "precomputed neighbor index is out of bounds",
                    ));
                };
                if *marker == row {
                    return Err(Error::invalid(
                        "duplicate index in precomputed neighbor row",
                    ));
                }
                *marker = row;
            }
        }
        Ok(Self {
            n,
            k,
            indices,
            distances,
            metric,
            method: NeighborMethod::Exact,
        })
    }

    pub fn n_nodes(&self) -> usize {
        self.n
    }
    pub fn k(&self) -> usize {
        self.k
    }
    pub fn indices(&self) -> &[u32] {
        &self.indices
    }
    pub fn distances(&self) -> &[f64] {
        &self.distances
    }
    pub fn method(&self) -> NeighborMethod {
        self.method
    }
    pub fn metric(&self) -> Metric {
        self.metric
    }

    /// Read the ranked indices and distances for one cell.
    ///
    /// Panics if `row >= self.n_nodes()`.
    pub fn row(&self, row: usize) -> (&[u32], &[f64]) {
        let range = row * self.k..(row + 1) * self.k;
        (&self.indices[range.clone()], &self.distances[range])
    }
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    distance: f64,
    id: u32,
}

impl Eq for Candidate {}
impl PartialEq for Candidate {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.distance
            .total_cmp(&other.distance)
            .then(self.id.cmp(&other.id))
    }
}
impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn bytes(elements: usize, width: usize) -> Result<usize> {
    elements
        .checked_mul(width)
        .filter(|&n| n <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("neighbor buffer dimensions overflow"))
}

fn add_bytes(a: usize, b: usize) -> Result<usize> {
    a.checked_add(b)
        .ok_or_else(|| Error::invalid("neighbor memory estimate overflows"))
}

fn elements(a: usize, b: usize) -> Result<usize> {
    a.checked_mul(b)
        .ok_or_else(|| Error::invalid("neighbor dimensions overflow"))
}

struct Points {
    data: Vec<f64>,
    norms: Vec<f64>,
    dim: usize,
    metric: Metric,
}

impl Points {
    fn pair(&self, a: usize, b: usize) -> f64 {
        if a == b {
            return 0.0;
        }
        let left = &self.data[a * self.dim..(a + 1) * self.dim];
        let right = &self.data[b * self.dim..(b + 1) * self.dim];
        match self.metric {
            Metric::Euclidean | Metric::SquaredEuclidean => {
                // Ranking uses squared distance for both settings.
                squared_distance(left, right)
            }
            Metric::Cosine => match (self.norms[a], self.norms[b]) {
                (0.0, 0.0) => 0.0,
                (0.0, _) | (_, 0.0) => 1.0,
                _ => (0.5 * squared_distance(left, right)).min(2.0),
            },
            Metric::Manhattan => lane_distance::<true>(left, right),
        }
    }

    fn candidate(&self, row: usize, other: usize) -> Candidate {
        Candidate {
            distance: self.pair(row, other),
            id: other as u32,
        }
    }

    fn output_distance(&self, distance: f64) -> f64 {
        if self.metric == Metric::Euclidean {
            distance.sqrt()
        } else {
            distance
        }
    }
}

#[inline]
fn squared_distance(left: &[f64], right: &[f64]) -> f64 {
    lane_distance::<false>(left, right)
}

// Independent accumulators let LLVM vectorize the hot loop while preserving
// one reduction order on each architecture, including scalar builds.
#[inline]
fn lane_distance<const L1: bool>(left: &[f64], right: &[f64]) -> f64 {
    let distance = |a: f64, b: f64| {
        let difference = a - b;
        if L1 {
            difference.abs()
        } else {
            difference * difference
        }
    };
    let (left, left_tail) = left.as_chunks::<4>();
    let (right, right_tail) = right.as_chunks::<4>();
    let mut lanes = [0.0; 4];
    for (a, b) in left.iter().zip(right) {
        for lane in 0..4 {
            lanes[lane] += distance(a[lane], b[lane]);
        }
    }
    let mut result = (lanes[0] + lanes[1]) + (lanes[2] + lanes[3]);
    for (&a, &b) in left_tail.iter().zip(right_tail) {
        result += distance(a, b);
    }
    result
}

fn bounded_push(heap: &mut BinaryHeap<Candidate>, cap: usize, item: Candidate) {
    if heap.len() < cap {
        heap.push(item);
    } else if let Some(mut worst) = heap.peek_mut()
        && item < *worst
    {
        *worst = item;
    }
}

fn query_workspace(n_cells: usize, cfg: &NeighborConfig, method: NeighborMethod) -> Result<usize> {
    if method == NeighborMethod::Approximate {
        return hnsw::reserve_bytes(n_cells, cfg);
    }
    let workers = {
        #[cfg(feature = "threads")]
        {
            rayon::current_num_threads().min(n_cells.div_ceil(cfg.block_size))
        }
        #[cfg(not(feature = "threads"))]
        {
            1
        }
    };
    let queries = elements(workers, cfg.block_size.min(n_cells))?;
    bytes(
        queries,
        add_bytes(
            bytes(cfg.k, size_of::<Candidate>())?,
            size_of::<BinaryHeap<Candidate>>(),
        )?,
    )
}

/// Prepared coordinates and optional HNSW links for repeated in-dataset queries.
pub struct NeighborIndex {
    n_cells: usize,
    points: Points,
    method: NeighborMethod,
    config: NeighborConfig,
    index: Option<hnsw::Index>,
}

pub fn search(
    values: &[f32],
    n_cells: usize,
    n_dims: usize,
    cfg: &NeighborConfig,
) -> Result<KnnGraph> {
    NeighborIndex::build(values, n_cells, n_dims, cfg)?.query_all()
}

impl NeighborIndex {
    pub fn build(
        values: &[f32],
        n_cells: usize,
        n_dims: usize,
        cfg: &NeighborConfig,
    ) -> Result<Self> {
        Self::prepare(values, n_cells, n_dims, cfg, |points| {
            Ok(hnsw::Index::build(points, n_cells, cfg))
        })
    }

    /// Load a saved HNSW index for the supplied embedding. Coordinate identity
    /// includes row order, selected dimensions, metric and normalization.
    /// Construction seed, degree and effort must match the saved index.
    pub fn load(
        path: &Path,
        values: &[f32],
        n_cells: usize,
        n_dims: usize,
        cfg: &NeighborConfig,
    ) -> Result<Self> {
        Self::prepare(values, n_cells, n_dims, cfg, |points| {
            persistence::read(path, points, n_cells, cfg)
        })
        .and_then(|result| {
            if result.index.is_some() {
                Ok(result)
            } else {
                Err(Error::invalid(
                    "loading a neighbor index requires approximate search",
                ))
            }
        })
    }

    /// Save HNSW link tables only. Supply the original embedding when loading.
    pub fn save(&self, path: &Path) -> Result<()> {
        let index = self
            .index
            .as_ref()
            .ok_or_else(|| Error::invalid("exact search has no approximate index to save"))?;
        persistence::write(path, &self.points, self.n_cells, &self.config, index)
    }

    fn prepare(
        values: &[f32],
        n_cells: usize,
        n_dims: usize,
        cfg: &NeighborConfig,
        make_index: impl FnOnce(&Points) -> Result<hnsw::Index>,
    ) -> Result<Self> {
        if n_cells == 0
            || n_cells > u32::MAX as usize
            || n_dims == 0
            || n_cells.checked_mul(n_dims) != Some(values.len())
        {
            return Err(Error::invalid("expected a nonempty row-major embedding"));
        }
        if cfg.k == 0 || cfg.k > n_cells - usize::from(!cfg.include_self) || cfg.block_size == 0 {
            return Err(Error::invalid(
                "invalid neighbor count or block size for this embedding",
            ));
        }
        let dim = if cfg.dimensions.is_empty() {
            n_dims
        } else {
            cfg.dimensions.len()
        };
        let output_len = elements(n_cells, cfg.k)?;
        let fixed = add_bytes(
            bytes(elements(n_cells, dim)?, size_of::<f64>())?,
            bytes(n_cells, size_of::<f64>())?,
        )?;
        let fixed = add_bytes(
            fixed,
            bytes(output_len, size_of::<f64>() + size_of::<u32>())?,
        )?;
        let method = match cfg.method {
            NeighborMethod::Auto if n_cells >= cfg.auto_threshold => NeighborMethod::Approximate,
            NeighborMethod::Auto => NeighborMethod::Exact,
            method => method,
        };
        let working = query_workspace(n_cells, cfg, method)?;
        let fixed = add_bytes(fixed, bytes(dim, size_of::<usize>())?)?;
        if add_bytes(fixed, working)? > cfg.memory_budget_bytes {
            return Err(Error::invalid("neighbor search exceeds its memory budget"));
        }

        let mut selected = cfg.dimensions.clone();
        selected.sort_unstable();
        if selected.last().is_some_and(|&col| col >= n_dims)
            || selected.windows(2).any(|w| w[0] == w[1])
        {
            return Err(Error::invalid(
                "neighbor dimensions must be distinct and in range",
            ));
        }
        let mut points = Points {
            data: Vec::with_capacity(n_cells * dim),
            norms: Vec::with_capacity(n_cells),
            dim,
            metric: cfg.metric,
        };
        for row in values.chunks_exact(n_dims) {
            let start = points.data.len();
            if cfg.dimensions.is_empty() {
                points.data.extend(row.iter().map(|&x| f64::from(x)));
            } else {
                points
                    .data
                    .extend(cfg.dimensions.iter().map(|&dim| f64::from(row[dim])));
            }
            let coordinates = &mut points.data[start..];
            if coordinates.iter().any(|v| !v.is_finite()) {
                return Err(Error::invalid(
                    "neighbor input has a non-finite selected coordinate",
                ));
            }
            let norm = coordinates.iter().map(|x| x * x).sum::<f64>().sqrt();
            if (cfg.l2_normalize || cfg.metric == Metric::Cosine) && norm != 0.0 {
                coordinates.iter_mut().for_each(|x| *x /= norm);
                points.norms.push(1.0);
            } else {
                points.norms.push(norm);
            }
        }

        let index = (method == NeighborMethod::Approximate)
            .then(|| make_index(&points))
            .transpose()?;
        Ok(Self {
            n_cells,
            points,
            method,
            config: cfg.clone(),
            index,
        })
    }

    pub fn method(&self) -> NeighborMethod {
        self.method
    }

    /// Bytes reserved by the index's coordinate and adjacency backing buffers.
    pub fn index_bytes(&self) -> usize {
        self.points.data.capacity() * size_of::<f64>()
            + self.points.norms.capacity() * size_of::<f64>()
            + self.index.as_ref().map_or(0, hnsw::Index::allocated_bytes)
    }

    /// Query every indexed cell using the parameters supplied at index creation.
    pub fn query_all(&self) -> Result<KnnGraph> {
        let Self {
            n_cells,
            points,
            method,
            config: cfg,
            ..
        } = self;
        let n_cells = *n_cells;
        let method = *method;
        let output_len = n_cells * cfg.k;
        let working = if method == NeighborMethod::Approximate {
            hnsw::workspace_bytes(n_cells, cfg)?
        } else {
            query_workspace(n_cells, cfg, method)?
        };
        let output_bytes = bytes(output_len, size_of::<u32>() + size_of::<f64>())?;
        if add_bytes(add_bytes(self.index_bytes(), working)?, output_bytes)?
            > cfg.memory_budget_bytes
        {
            return Err(Error::invalid("neighbor query exceeds its memory budget"));
        }
        let mut indices = vec![0; output_len];
        let mut distances = vec![0.0; output_len];
        let write_block = |block: usize, indices: &mut [u32], distances: &mut [f64]| {
            let k_other = cfg.k - usize::from(cfg.include_self);
            let query_start = block * cfg.block_size;
            let query_count = indices.len() / cfg.k;
            let mut heaps: Vec<_> = (0..query_count)
                .map(|_| BinaryHeap::with_capacity(k_other))
                .collect();
            if k_other > 0 {
                for candidates in (0..n_cells).step_by(cfg.block_size) {
                    let end = candidates.saturating_add(cfg.block_size).min(n_cells);
                    for (row, heap) in heaps.iter_mut().enumerate() {
                        let row = query_start + row;
                        for other in candidates..end {
                            if row != other {
                                bounded_push(heap, k_other, points.candidate(row, other));
                            }
                        }
                    }
                }
            }
            for (row, ((i, d), mut heap)) in indices
                .chunks_exact_mut(cfg.k)
                .zip(distances.chunks_exact_mut(cfg.k))
                .zip(heaps)
                .enumerate()
            {
                let skip = usize::from(cfg.include_self);
                if cfg.include_self {
                    i[0] = (query_start + row) as u32;
                }
                for col in (skip..cfg.k).rev() {
                    let candidate = heap.pop().expect("validated k has enough candidates");
                    i[col] = candidate.id;
                    d[col] = points.output_distance(candidate.distance);
                }
            }
        };
        match method {
            NeighborMethod::Exact => {
                let block_len = cfg.block_size.min(n_cells) * cfg.k;
                #[cfg(feature = "threads")]
                {
                    use rayon::prelude::*;
                    indices
                        .par_chunks_mut(block_len)
                        .zip(distances.par_chunks_mut(block_len))
                        .enumerate()
                        .for_each(|(b, (i, d))| write_block(b, i, d));
                }
                #[cfg(not(feature = "threads"))]
                {
                    for (b, (i, d)) in indices
                        .chunks_mut(block_len)
                        .zip(distances.chunks_mut(block_len))
                        .enumerate()
                    {
                        write_block(b, i, d);
                    }
                }
            }
            NeighborMethod::Approximate => self
                .index
                .as_ref()
                .expect("prepared approximate index")
                .query_all(points, n_cells, cfg, &mut indices, &mut distances),
            NeighborMethod::Auto => unreachable!(),
        }
        Ok(KnnGraph {
            n: n_cells,
            k: cfg.k,
            indices,
            distances,
            metric: cfg.metric,
            method,
        })
    }
}

mod hnsw;
mod persistence;
