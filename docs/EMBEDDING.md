# Embedding

The Rust embedding APIs accept cell-aligned, row-major coordinates and
return cell-aligned, row-major coordinates. They use explicit seeds. Keep
input barcode order with the computed output. Both optimizers run on the CPU.

## UMAP

Use `embedding::umap::fit_points` to build a neighbor list from selected
embedding dimensions, `fit` to reuse sorted neighbors, or `fit_graph` to
embed a symmetric, loop-free graph of fuzzy membership values. Keep the
UMAP fuzzy graph separate from the shared nearest neighbor graph used for
community detection.

`n_neighbors` counts the cell itself, and is capped at the number of
observations. At least two observations are required. Each row uses
`n_neighbors - 1` distinct other observations. Zero distances to duplicate
observations are kept. Fractional local connectivity interpolates across
positive distances. Bandwidth fitting targets the base-two logarithm of
the effective neighbor count. Set operation mixing interpolates between
fuzzy union and intersection.

The curve fit uses damped least squares on 300 distances in units of
`spread`. Optimization uses edge-weight-dependent positive sampling,
negative sampling, and a linear learning-rate schedule. The defaults use
two output dimensions, 15 neighbors, `min_dist=0.1`, `spread=1`, 500 epochs
and seed 42. `Initialization` supports random, PCA, user coordinates, and
spectral initialization. Spectral initialization uses the nontrivial
normalized Laplacian eigenvectors from a bounded Lanczos basis per
connected component. Disconnected components are initialized on a grid.
This is a separate initialization policy from the reference package.
Coordinates depend on the seed, optimizer, and spectral approximation.

For `N` observations, `K` neighbors, `E` directed fuzzy graph entries,
`D` output dimensions, and Lanczos width `W`, fuzzy graph construction
stores `O(NK + E)` entries and sorts the sparse edges. Spectral
initialization uses `O(NW + W²)` workspace with `W` capped at 256.
Optimization stores `O(E + ND)` data and processes scheduled edges
sequentially. A workspace budget is checked at each stage. Neighbor
search can use the exact, approximate, or automatic backend.

See [UMAP algorithm documentation](https://umap-learn.readthedocs.io/en/latest/how_umap_works.html).

## t-SNE

`embedding::tsne::fit` accepts row-major points and uses squared Euclidean
distances to fit Gaussian affinities. Both modes symmetrize and normalize
the high-dimensional affinities, then optimize the Student-t objective.
The optimizer supports early exaggeration, momentum, adaptive gains, and
seeded random or PCA initialization. User-supplied coordinates are also
accepted. Spectral initialization is available through UMAP.

Exact mode computes all pairwise affinities and checks its quadratic
memory estimate before allocation. Use it for small inputs. Barnes–Hut
mode accepts two output components. It computes affinities from up to
`ceil(3 * perplexity)` non-self neighbors and uses a quadtree to approximate
the repulsive force. Set `theta=0` to evaluate repulsion directly.
`fit_points_with_neighbors` accepts the neighbor backend settings, and
`fit_neighbors` can consume precomputed squared Euclidean distances.
The default `fit` entry point uses exact search to build the sparse lists.
The reported Barnes–Hut KL uses the sparse affinities and approximate
normalization. Exact KL uses all fitted affinities and an exact denominator.

For `N` observations, output dimension `D`, and `K` sparse neighbors,
exact optimization takes `O(N²D)` work per iteration and stores
`O(N² + ND)` data. Barnes–Hut stores `O(NK + N)` data and typically
takes `O(NK + N log N)` work per iteration for dispersed points.
Search time depends on the selected neighbor backend. The tree permits
coincident points and bounds subdivision depth. Optional parallel force
accumulation uses fixed blocks and an ordered normalization reduction.

See [the t-SNE papers and algorithm overview](https://lvdmaaten.github.io/tsne/).

## Verification

`cargo test --locked --test embeddings` checks analytical fuzzy graph
fixtures, the UMAP curve fitted by SciPy, small and disconnected graph
inputs, deterministic coordinates, and separation of synthetic t-SNE
groups with both optimizers. Unit tests also compare quadtree repulsive
forces against the direct sum and check Gaussian affinity entropy.
Layout quality should be evaluated by neighborhood metrics or objective
values because equivalent embeddings can differ in orientation.

`python3 tests/analysis_reference.py MEX_DIR RESULT_DIR --reference-layout`
checks the PBMC3k preset against SciPy sparse operations, Scanpy VST,
LAPACK SVD, NetworkX Louvain, and the installed umap-learn fuzzy graph
and layout. The script reports actual software versions and writes
`analysis-reference.json` in the result directory. It measures parity
for the configured data and settings. The numerical tests allow ordinary
optimization differences in the final layout.

### PBMC3k t-SNE measurements

The release binary built with Rust 1.100.1 ran on Apple M1 (8 GiB RAM,
macOS 27.0.1) with four requested threads. Input was PBMC3k after
quality control, with 2,638 cells and the first 10 standardized principal
components. Both modes used perplexity 30, 500 iterations, and seed 42.
Each CLI run included loading, preprocessing, PCA, SNN, Louvain, and TSV
serialization. UMAP, markers, and H5AD output were disabled.

| Method | Runs | t-SNE stage | CLI wall time | Maximum observed RSS | Trustworthiness at 15 |
|---|---:|---:|---:|---:|---:|
| Barnes–Hut | 2 | 1.043–1.046 s | 8.20–8.74 s | 71.36 MiB | 0.98431 |
| Exact | 1 | 19.372 s | 27.16 s | 197.45 MiB | 0.98503 |

The two Barnes–Hut coordinate tables were byte-identical. Trustworthiness
uses the same Euclidean PC input for both layouts. These are observations
for this dataset and host. Initialization, perplexity, dataset size, and
thread settings can change performance and layout quality.

Save this JSON as `tsne.json`. Change `method` to `exact` for the second mode.

```json
{
  "threads": 4,
  "umap": null,
  "markers": false,
  "export_h5ad": false,
  "tsne": { "method": "barnes-hut", "iterations": 500 }
}
```

```bash
cargo build --release --locked
/usr/bin/time -l target/release/kira-scg analyze \
  --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --config tsne.json --out target/pbmc3k-tsne
```

The JSON in `target/pbmc3k-tsne/summary.json` records the t-SNE stage time
separately from TSV writing. The command uses macOS `time -l` to measure
the entire CLI and report maximum resident set size in bytes.
