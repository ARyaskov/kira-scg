# Neighbors, graphs, and communities

## Nearest neighbors

`neighbors::search` accepts contiguous row-major `f32` coordinates. The
configuration selects zero-based dimensions, distance, self-neighbor policy,
L2 normalization, tile size, backend, and memory budget. Use
`pipeline::with_threads` to set the thread count when the `threads` feature
is enabled. Results are ranked by distance and then cell index. If requested,
self occupies the first slot, including when coordinates are duplicated.

Euclidean, squared Euclidean, Manhattan and cosine distances use `f64`
arithmetic. Cosine is half the squared L2 distance between normalized
vectors. Two zeros have distance zero and a zero and a nonzero have distance
one. Constructor validation rejects missing, duplicate, or out-of-range
dimensions and non-finite coordinates in the selected dimensions.

Exact search tiles queries and candidates and uses one bounded heap per
query. It takes `O(N²(D + log K))` worst-case time for `N` cells, `D`
selected dimensions and `K` neighbors. It uses `O(ND + NK + TBK)` numeric
memory for `T` workers and query tile size `B`. Independent accumulator
lanes let LLVM generate vector operations where available while keeping a
fixed reduction order. There are no hand-written architecture-specific
distance kernels or separate AVX2 measurements.

Approximate search uses a seeded [HNSW graph](https://arxiv.org/abs/1603.09320)
with configurable degree and construction and query beam widths. In
practice it evaluates a subset of edges, but construction and search time
depend on the input geometry. If a graph search yields fewer than the
requested distinct neighbors, it completes that row with an exact scan.
Construction and queries are currently sequential. Query buffers are
reused and their memory is bounded. The exact setting always runs an exact
search. Auto uses approximate search from 100,000 cells by default. The
threshold is configurable and limits exposure to quadratic time. It does
not predict the fastest backend for every workload.

Use `NeighborIndex::build`, `query_all`, `save` and `load` to reuse an
index. A saved HNSW index contains versioned little-endian adjacency lists.
The caller supplies the selected embedding in original row order when
loading. Loading checks the transformed coordinates, selected dimensions,
metric, normalization, construction parameters, row degrees, edge targets,
layers and integrity checksum. The hashes detect accidental mismatches and
corruption. They are noncryptographic. Adjusting search effort or `k` at
load does not require a rebuild. The memory limit covers numeric buffers.
Caller input, language runtime and thread stacks contribute separately to
peak process RSS.

## Graphs

`WeightedGraph` owns sorted CSR with `u64` offsets, `u32` vertex IDs, and
`f32` edge weights. Neighbor graphs support directed, symmetric union and
mutual edges. A distance graph can store zero-weight edges for duplicate
points. Connectivity diagnostics describe graph topology, including
stored zero-weight edges. The clustering objectives use positive weights.

`graph::snn` computes exact Jaccard similarity for all pairs sharing a
neighbor. This can retain a pair outside the directed or symmetric KNN
edge set. It follows the [Seurat 6.0.1 SNN implementation](https://github.com/satijalab/seurat/blob/v6.0.1/src/snn.cpp)
by retaining edges with weight greater than or equal to the threshold.
Use `1.0 / 15.0` for the standard Seurat pruning setting. Matching a
reference also requires identical ranked neighbor sets and self-loop policy.
`snn_with_diagnostics` reports rejected overlaps and does not count
diagonals omitted by self-loop policy.

Construction uses inverted postings and one reusable overlap array. Its
work before output sorting is proportional to the sum of squared posting
lengths. A dense output is possible with highly overlapping neighbor sets.
The first pass checks the exact retained edge count against the configured
budget. The second pass emits sorted CSR with `O(NK + N + E)` memory for
`E` retained directed edges. No dense adjacency or distance matrix is used.

## Clustering

`clustering::cluster` accepts a symmetric weighted graph and an optional
initial membership per node. Each start reuses the graph and runs
sequentially. Seeds, starts, local passes, aggregation levels, resolution,
and gain tolerance are configurable. The result includes membership,
sizes, objective, modularity, and per-start diagnostics. The result marks
convergence false if a configured iteration cap prevents the stability
checks from completing.

Louvain alternates greedy local moving and graph aggregation.
The integrated analysis uses `seurat-louvain`, also available with
`cluster --method seurat-louvain`. Like the serial
[Seurat optimizer](https://github.com/satijalab/seurat/blob/v6.0.1/src/ModularityOptimizer.cpp),
it excludes the input diagonal, retains internal edge weights after
aggregation and shares one seeded 48-bit random stream across starts.
Each start can revisit the original graph up to `louvain_iterations` times.
It does not run Seurat's separate singleton grouping step.
Standalone `louvain` retains the original loop and seed conventions.

Leiden alternates local moving, constrained random refinement within
communities, and aggregation by the refined partition with inherited
parent memberships. It repeats from the original graph and splits
disconnected parent components before refinement. This implementation
uses full local sweeps. Its schedule and random draws can differ from
[the reference algorithm](https://arxiv.org/abs/1810.08473).

For modularity, the null model uses weighted node degrees and the sum of
all directed adjacency weights. Outside the serial Seurat mode, a stored loop contributes once to the
degree. When importing a representation in which loops contribute twice,
double the diagonal weights before clustering. The Constant Potts Model
instead uses original node cardinalities and the penalty
`resolution * size * (size - 1) / 2` per community. Aggregation retains
internal weight and combines original cardinalities. Positive-weight
disconnected components remain separate under singleton initialization.
There is no forced assignment of isolated cells to another cluster.

## Benchmarks

The benchmark uses 20-dimensional Gaussian clusters generated in memory,
20 Euclidean neighbors, a single fixed embedding seed, and HNSW degree
24 and effort 128. Measurements include four requested Rayon threads for
exact queries and one worker for HNSW. Index size is reserved numeric
backing storage. RSS is the process maximum, including both results when
running both methods. Benchmark runs used an Apple M1 with 8 GiB and
macOS 27.0.1, Rust 1.100.1, and the release profile. Times for two seeds
are reported as a range. There was no separate warmup and the 100,000-cell
row has one observation. Results are workload-specific.

| Cells | Exact query, s | HNSW build, s | HNSW query, s | Recall@20 | HNSW index, MiB | Peak RSS, MiB |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2,700 | 0.016–0.019 | 0.147–0.148 | 0.069 | 1.000000 | 1.06 | 5.28 |
| 10,000 | 0.169–0.170 | 0.656–0.664 | 0.350–0.354 | 0.999975 | 3.94 | 12.19 |
| 50,000 | 5.600 | 5.320–5.489 | 4.539–4.968 | 0.999857 | 19.70 | 35.44 |
| 100,000 | 23.492 | 18.647 | 20.888 | 0.999791 | 39.40 | 46.69 |

The 50,000-cell exact run used index seed 71. Seed 42 ran the approximate
backend alone. The approximate backend was faster for repeat query time at
50,000 and 100,000 cells. Exact search had shorter total index plus query
time through the largest measured dataset. These results do not establish
recall on biological embeddings or performance at 500,000 and 1,000,000
cells.

```bash
cargo build --release --locked --example neighbor_bench
target/release/examples/neighbor_bench 2700 42 4 both
target/release/examples/neighbor_bench 2700 71 4 both
target/release/examples/neighbor_bench 10000 42 4 both
target/release/examples/neighbor_bench 10000 71 4 both
target/release/examples/neighbor_bench 50000 42 4 approximate
target/release/examples/neighbor_bench 50000 71 4 both
target/release/examples/neighbor_bench 100000 42 4 both
```

On macOS prefix a run with `/usr/bin/time -l` for peak RSS in bytes.

## Independent clustering validation

The igraph 1.0.0 check passes the same symmetric weighted graphs to both
implementations. It covers a weakly connected cycle of cliques, a
disconnected graph with a self-loop, and the Zachary karate club graph.
Louvain and Leiden used the modularity objective at resolutions 0.5, 1.0
and 1.7. Leiden also ran with CPM at resolution 0.3. Each algorithm used
12 seeded starts.

The partitions and objectives matched for all 18 modularity comparisons
and both weighted CPM fixtures. On karate club CPM, both found objective
22.1 and the adjusted Rand index was 0.80331. Distinct assignments can
attain the same objective. Every Leiden partition was connected at the
community level. Separately, Rust tests check SNN edges against direct
neighbor-set intersections, and modularity against an independent dense
formula. These comparisons establish behavior on the tested graphs.
See the [independent Seurat workflow](SEURAT_VALIDATION.md) for
same-graph and end-to-end results.

```bash
python3 -m pip install igraph==1.0.0
cargo build --locked --example cluster_reference
python3 tests/cluster_igraph.py target/debug/examples/cluster_reference
```
