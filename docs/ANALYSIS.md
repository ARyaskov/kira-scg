# Native PBMC3k analysis

Run these commands from the checkout. The native workflow needs the Rust
toolchain pinned in the repository, a C compiler and CMake for bundled HDF5.
See the [Seurat validation report](SEURAT_VALIDATION.md) for independent comparisons. Use a fresh output path for each run.

## Input and analysis

The [10x PBMC3k archive](BENCHMARKS.md#public-inputs) contains 2,700 cells.
Keep the download and results outside Git. The checksum below applies to
the compressed archive. On Linux, `sha256sum -c -` also works.

```bash
set -e
cargo build --release --locked
export PATH="$PWD/target/release:$PATH"
mkdir -p target/pbmc3k
archive=target/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
curl -fL https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz -o "$archive"
echo "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5  $archive" | shasum -a 256 -c -
tar -xzf "$archive" -C target/pbmc3k
M=target/pbmc3k/filtered_gene_bc_matrices/hg19
OUT=target/pbmc3k-analysis
KIRA_STATS=1 kira-scg analyze --input "$M" --out "$OUT" \
  --coerce-integral-counts --threads 4 --seed 42 --dims 1:10 \
  --signatures signatures/human_pbmc.tsv --plots all --checkpoint
kira-scg validate --input "$OUT/analysis.h5ad" --out target/pbmc3k-validation
kira-scg analyze --input "$M" --coerce-integral-counts --config "$OUT/config.json" \
  --resume "$OUT/pca/checkpoint.bin" --out target/pbmc3k-replay
for t in "$OUT"/*/*.tsv; do cmp "$t" "target/pbmc3k-replay/${t#"$OUT"/}"; done
```

The archive declares a real Matrix Market matrix but uses integer tokens.
Explicit coercion parses those tokens directly as unsigned integers. Use this
option only for verified counts. The ordinary real-valued path stores f32.
For H5AD input with normalized X choose the raw count layer with
`--layer counts`. See [input provenance](EXPRESSION_SCALES.md).

## Configuration and filtering

The integrated command has built-in PBMC-style defaults. There is no named
`--profile` switch. A partial JSON object passed via `--config` overrides
defaults recursively. Arrays and nulls replace values. Explicit options
override the file. Top-level seed and workspace budget propagate to child
stages during resolution. CLI indices in `--dims 1:10` are one-based and
inclusive. JSON dimension indices start at zero. Use the same input,
layer, coercion, metadata and numeric-column flags on replay. These
input options are outside the numerical configuration. Signature records
are embedded in the resolved file.

The original `qc` defaults remain simultaneous. The integrated preset
checks at least 200 detected RNA features per cell, then at least three
cells per RNA feature, following the order in
[SeuratObject's assay constructor](https://github.com/satijalab/seurat-object/blob/main/R/assay5.R).
`--features-first` applies the feature mask before the first cell test.
The library's standalone `SequentialFilter::default()` uses features first.
After recomputing metrics on retained features, keep cells with more than
200 and fewer than 2,500 detected genes and mitochondrial fraction below
0.05. Zero libraries fail. Set `filter.strict_min`, `strict_max`, or
`strict_mt` to false to include equality for that test. Use
`filter.final_min_cells` for a final feature pass. No second iteration
of the cell filter follows it. Empty retained libraries stop analysis.

The mitochondrial set combines case-sensitive `mt_prefixes` (default
`["MT-"]`) with `mt_genes` IDs or symbols. Set prefixes to an empty
array for just the explicit list, or to null with an empty list to retain
imported flags. The input report includes all modalities in original totals.
The analysis uses RNA features. Fractions run from zero to one.

```bash
cat >target/alternate.json <<'JSON'
{
  "filter": {"initial_cells_first": false, "final_min_cells": 3},
  "regress": ["pct_mt", "n_counts"],
  "scaling": {"clip_max": null},
  "neighbors": {"method": "auto", "auto_threshold": 100000},
  "clustering": {"method": "leiden"},
  "additional_resolutions": [0.8, 1.2],
  "umap": {"n_components": 3},
  "tsne": {"method": "barnes-hut", "iterations": 500},
  "plots": {"features": ["CD3D", "MS4A1"], "svg": true, "png": false}
}
JSON
kira-scg analyze --input "$M" --coerce-integral-counts --config target/alternate.json \
  --out target/pbmc3k-alternate --threads 4 --signatures signatures/human_pbmc.tsv
```

For additional covariates, supply a barcode-aligned [metadata TSV](METADATA.md).
Use `--numeric` for numerical fields. OLS uses the design's numerical column
space. Decide whether each covariate should be regressed for the experiment.

## Ownership, computation and outputs

`analysis::run` consumes a validated gene-by-cell CSC dataset. The
sequential pass computes masks and original-axis decisions before compaction.
The existing pipeline computes QC, count VST and log1p normalization at
10,000 per cell. Retained counts accompany normalized expression. Original
unfiltered values stay in the source file. `AnalysisResult` holds the
retained dataset, QC, selections, projection, graph, partitions, layouts,
markers, annotations and resolved settings. Temporary operator workspaces
drop after projection. The result retains final arrays until written or
dropped. Individual public stage APIs allow earlier release.

- [Scaling and PCA](SCALING.md) use the 2,000 VST genes by default,
  sample SD, upper clipping at 10, 50 weighted randomized PCs, oversampling
  20 and five power iterations. The integrated defaults use interpolated
  `seurat-vst` and a block Krylov sketch when the budget allows it.
  Set `krylov_pca` to false for the final iterate only. Exact SVD is opt-in. Select all retained
  genes or ordered IDs via `all_genes` or `feature_ids`.
- [Neighbors and communities](GRAPH.md) use exact Euclidean KNN on PCs
  1 through 10, K=20 including self, Jaccard SNN with loops and threshold
  1/15, and ten serial `seurat-louvain` starts at resolution 0.5. The
  optimizer excludes the input diagonal from modularity. Additional resolutions
  share a graph. The first partition supplies markers and labels.
  Use [`--stable-clustering`](STABILITY.md) to choose a start by agreement
  after perturbing cell filters. The default maximizes the graph objective.
- [Embeddings](EMBEDDING.md) use a separate cosine neighborhood of size
  30 for UMAP, spectral initialization, minimum distance 0.3 and 500 epochs.
  Set `umap` to null to skip. Optional t-SNE operates on selected PC scores.
- [Markers](MARKERS.md) use normalized expression for one cluster versus
  the rest. The group mean for fold change is (sum of expm1 values + 1)
  divided by group size. Subtract the two base-2 log means. Detection
  measures positive expression. Two-sided asymptotic Wilcoxon uses
  midranks, tie correction and no continuity adjustment. Bonferroni
  counts all retained genes. Filtering requires detection of at least
  0.1 in either group and positive log2 fold change of at least 0.25.
  The default retains the top 20 by p-value. The library also exposes
  pooled disjoint groups, both directions, minimum detection difference,
  AUROC ranking and BH adjustment. Cells within a sample do not establish
  independent replication for condition-level inference. Use
  [pseudobulk](PSEUDOBULK.md) with biological samples.
- [Signatures](../signatures/human_pbmc.tsv) are illustrative, informed
  by the [PBMC tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial).
  Edit the TSV or provide a JSON array with the same fields. Set signed
  weights explicitly. A marker contributes its weight times the square
  root of detection times positive relative enrichment over other cells.
  Hierarchical scoring also multiplies by the ratio of the current mean
  to the peak group mean of that marker. This discounts shared markers
  outside their strongest group without requiring specific marker names.
  Divide by the sum of absolute weights, including missing markers.
  The best candidate
  must clear evidence, score and margin thresholds. Inspect support,
  conflicting and missing genes, the runner-up score and abstentions.
  The [annotation guide](ANNOTATION.md) describes recursive selection,
  held-out confidence calibration and explicit abstention.
  Use `evidence.rename` for manual overrides. Unique labels passed to
  `annotation::score` give per-cell scores.
- [Plots](PLOTS.md) render SVG, PNG and PDF without a display. Sampling applies
  to rendering only. [Standalone expression](EXPRESSION_CLI.md) and
  [geometry](GEOMETRY_CLI.md) guides cover all stage commands.

The writer publishes a fresh directory through a temporary sibling.
`summary.json` contains dimensions, cluster sizes and timings.
`pipeline_step.json` points to the summary and configuration.
`qc/summary.json` records stage dimensions, original and intermediate
metrics, reasons and zero-based retained positions (null for removal).
`qc/retained.json` describes the subsequent retained-matrix QC pass.
`qc/cells.tsv` and `hvg/genes.tsv` contain final metrics. See `pca/`
for scores, loadings, variance, diagnostics and scaling parameters.
`neighbors/`, `graph/` and `clustering/` hold summaries. Tables live in
`clustering/`, `embedding/` and `markers/`. Evidence is in
`annotation/annotations.json`. Use `--no-tables` to skip redundant TSVs.
Marker TSV output follows marker enablement. Use `--no-h5ad` to omit HDF5.
The PCA checkpoint requires no regression. It validates version, retained
counts, axes, selected features, projection options and checksum. Resume
repeats input preparation and downstream stages. HNSW persistence uses
the standalone neighbor command.

H5AD X holds normalized cell-by-gene CSR with aligned counts in
`layers/counts`. Inspect obs for QC, categorical memberships, annotations
and metadata, var for gene and scaling fields, obsm for X_pca, X_umap
and optional X_tsne, and varm/PCs for aligned loadings. In obsp,
`distances` holds ranked-neighbor distances in sparse form, `snn` holds
clustering weights and `connectivities` holds UMAP fuzzy weights when
enabled. These neighborhoods can use different metrics and sizes. Read
both uns/neighbors and uns/umap. uns/kira_scg carries versioned provenance.
The native reader supports these analysis arrays, with structural checks
via `validate`. Preserve the result directory for full reports and marker
evidence. Arbitrary third-party H5AD fields are outside this round trip.

Optional R conversion uses the existing Seurat and zellkonverter validation
environment. It imports counts, normalized data, metadata and available
embeddings, checks axes and leaves graphs, loadings and reports in the
original files. This adapter has not been run locally.

```bash
Rscript scripts/analysis_to_seurat.R "$OUT/analysis.h5ad" target/pbmc3k.rds
```

## Resource planning

For N cells, G genes, Z stored entries and sketch width L, sparse QC and
normalization take O(Z + N + G) per pass. VST adds a local trend fit.
Randomized PCA stores O((N + G)L) sketch elements besides the sparse
input and output. Each power iteration includes two sparse products and
O((N + G)L²) orthogonalization. Clipped regression and exact SVD have
different costs described in the scaling guide. Community sweeps scan
adjacency and vertices, with aggregation and repeated starts adding
passes. The graph can become dense for highly shared neighborhoods.
Wilcoxon ranking sorts nonzero observations per gene with an implicit zero
block. Annotation scans stored values and accumulates signature features
per group. Use stage budgets, limit redundant tables, and inspect graph
density before increasing N. The default 512 MiB numeric workspace budget
is per component. It excludes input, persistent outputs, stacks, allocator
overhead and some temporary buffers. Peak process RSS can exceed it.
