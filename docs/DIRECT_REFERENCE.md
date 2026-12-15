# Direct PBMC3k reference checks

> The measurements below predate the integrated Seurat defaults.
> See the [updated direct and end-to-end results](SEURAT_VALIDATION.md).

These checks compare persisted outputs from the PBMC3k analysis with direct
formulas and independent libraries. The scalar checks use Python and
`h5dump`. The optional numerical checks use NumPy, h5py, and NetworkX.
The comparison of Louvain uses the exported SNN graph as the common input.
The marker check uses the exported cluster assignments and the normalized
expression values. These checks measure individual stages. End-to-end
agreement with Seurat or Scanpy requires their separate reference workflows.

## Reproduction

Build the release executable and extract the checksum-verified PBMC3k
archive described in [the benchmark guide](BENCHMARKS.md#public-inputs).
Run the analysis with default thresholds, expression settings, PCA
dimensions, graph parameters, and marker policy.

```bash
cargo build --release --locked
target/release/kira-scg analyze \
  --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --out target/pbmc3k-reference --threads 4 --coerce-integral-counts

python3 tests/pbmc3k_direct.py \
  target/pbmc3k/filtered_gene_bc_matrices/hg19 target/pbmc3k-reference
```

Add `--numpy` in the reference environment to run scaling, exact LAPACK PCA,
NetworkX Louvain, and marker checks. The measured versions were NumPy 2.5.5,
h5py 3.16.0, and NetworkX 3.7. Use `--skip-scalar --markers-only` to check
just the marker table from an existing result directory. The script writes
the metrics as JSON to standard output. The direct graph comparisons use
all retained cells.

The t-SNE benchmark configurations and measured pipeline settings are in
[the embedding guide](EMBEDDING.md#pbmc3k-t-sne-measurements). Capture the
macOS timing log and use a fresh output directory for each run.

```bash
/usr/bin/time -l target/release/kira-scg analyze \
  --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --config tsne.json --out target/pbmc3k-tsne 2>target/pbmc3k-tsne-time.log

python3 tests/pbmc3k_direct.py \
  target/pbmc3k/filtered_gene_bc_matrices/hg19 target/pbmc3k-reference \
  --skip-scalar --timed-tsne target/pbmc3k-tsne target/pbmc3k-tsne-time.log
```

Repeat `--timed-tsne RESULT_DIR TIME_LOG` for further runs. The output records
per-run stage seconds, process wall time, maximum RSS, coordinate checksums,
and trustworthiness. RSS values are parsed in bytes from macOS `time -l` logs.
The coordinate check uses the exact PCA dimensions recorded in each run.

## Observations

Release analysis on Apple M1 (8 GiB RAM, macOS 27.0.1), Rust 1.100.1,
four requested threads, seed 42. The reference retained 2,638 of 2,700
cells and 13,714 features. All 2,238,732 retained nonzero counts agreed
exactly. The archived Matrix Market header declares real counts, but its
values are integer tokens. Explicit integral parsing stores them as uint64.

| Check | Observation |
|---|---|
| Retained axes | Every barcode and feature agreed in order |
| Mitochondrial fraction | Maximum absolute difference 3.15e-9 |
| Log normalization | Maximum absolute difference 3.30e-7 |
| Scaling parameters | Maximum mean difference 1.36e-8 and SD difference 1.03e-8 |
| PCA on the same selected genes | Top-10 subspace overlap 0.98611 and maximum angle 16.11 degrees |
| Singular values | Maximum relative error 0.9679% among the first 10 and 3.6142% among all 50 |
| PCA relative reconstruction error | 0.92791 for randomized rank 50 and 0.92618 for exact rank 50 |
| Exact Euclidean KNN | All 2,638 rows agreed. Maximum absolute distance error 7.11e-15 |
| SNN | All 194,148 directed entries agreed. Maximum absolute weight error 2.75e-8 |
| UMAP fuzzy graph | Weight error up to 1.96e-7. Largest unmatched weight 3.44e-46, below float32 rounding range |
| UMAP layout | Trustworthiness 0.97064 and continuity 0.98461 at 15 neighbors |
| Louvain against NetworkX on the same SNN | Nine clusters in each result, ARI 0.94717, modularity 0.87789 versus 0.87619 |
| Exported markers | 180 rows with maximum log2 fold-change error 4.66e-15 and exact detection fractions and AUROCs |
| Marker p-values | 169 rows above the numerical comparison threshold. Maximum natural-log p-value and adjusted p-value errors each 3.58e-12 |
| Barnes–Hut t-SNE | Median stage time 1.044 s over two runs, maximum RSS 71.36 MiB, byte-identical TSVs, trustworthiness 0.98431 |
| Exact t-SNE | One stage observation of 19.372 s, RSS 197.45 MiB, trustworthiness 0.98503 |

The PCA comparison uses subspace angles to handle sign and near-degenerate
axes. Reported reconstruction errors are relative Frobenius norms.
The Louvain reference halves each CSR diagonal weight before passing the
undirected loop to NetworkX, which counts a self-loop twice in node degree.
The marker comparison covers exported rows under the default two-sided
asymptotic Wilcoxon settings, with tie correction and Bonferroni adjustment
over all retained genes. The p-value comparison uses a 1e-300 floor for
comparison in natural-log space. It leaves the top-marker ranking against
other pipelines open.

These measurements do not evaluate HVG parity or the quality of the complete
Seurat or Scanpy workflow. See [the external reference script](../tests/analysis_reference.py)
for the wider comparison harness.
