# kira-scg

kira-scg is a Rust CLI and library for sparse single-cell RNA-seq analysis, marker discovery, and pseudobulk aggregation.

## Complete analysis

Build with the repository pin (Rust 1.100.1) and run from the checkout.

```bash
cargo build --release --locked
target/release/kira-scg analyze --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --out results --coerce-integral-counts --threads 4 --seed 42 \
  --signatures signatures/human_pbmc.tsv --plots all --checkpoint
```

The [PBMC3k guide](docs/ANALYSIS.md) covers input download, QC thresholds,
scaling, optional regression, PCA, exact or approximate search, SNN, Louvain
or Leiden, UMAP, optional t-SNE, markers, annotation, plots, H5AD and replay.
See [standalone expression](docs/EXPRESSION_CLI.md) and
[geometry commands](docs/GEOMETRY_CLI.md) for individual stages.

The [PBMC3k comparison with Seurat 6.0.1](docs/SEURAT_VALIDATION.md)
measured end-to-end ARI 0.98770. The separate Scanpy and NetworkX workflow
with diagonal weights scored 0.89065, below its 0.90 target. The
[earlier report](docs/ANALYSIS_VALIDATION.md) records baseline timings.
See the [machine-readable status](docs/analysis-status.json) for scope.

The [multi-cohort comparison](docs/COHORT_VALIDATION.md) tests the Seurat
tutorial defaults (PBMC3k ARI 0.98012), two additional PBMC samples and
cross-donor label transfer in pancreatic islets. It covers
[hierarchical annotation](docs/ANNOTATION.md), [pooled contrasts](docs/MARKERS.md),
[figure layouts](docs/PLOTS.md), [SCT residuals](docs/SCT.md) and
[batch integration](docs/INTEGRATION.md).

## Assays, models and large matrices

- [SCT](docs/SCT.md) fits regularized models, emits corrected UMI counts and prepares pooled counts at a shared depth with `sct --recorrect`.
- [Layers](docs/LAYERS.md) stores multiple assays, splits layers by barcode metadata and joins sparse matrices by feature ID with `layers`.
- [MapQuery](docs/MAPPING.md) integrates RNA batches using RPCA or CCA, transfers annotations and projects queries onto a fixed UMAP with `map-query`.
- [Sketch](docs/SKETCH.md) builds an on-disk sparse index, samples cells by leverage and projects the full input with `sketch`.

## Existing workflows

The CLI supports

- loading 10x MEX bundles, Cell Ranger HDF5, and AnnData H5AD matrices and layers
- QC metrics for cells and genes
- cell/gene filtering
- optional normalization (`log1p` after library-size scaling)
- [batch-aware HVG selection](docs/HVG.md) with `scanpy-seurat`, `seurat-v3`, `seurat-vst`, `kira`, and `legacy-dispersion`
- optional PCA
- optional AnnData `.h5ad` export
- barcode-aligned categorical and numeric metadata
- Welch testing, Wilcoxon rank-sum, AUROC, fold changes, and p-value correction
- exact count pseudobulk with biological-sample validation

## Requirements
- Rust toolchain with `rustc >= 1.100`
- C compiler and CMake for the bundled HDF5 build with the default features. PCA uses pure-Rust faer.
- Use `cargo build --release --no-default-features` for sequential MEX input, QC, and statistical commands. `threads` enables Rayon, and `hdf5-io` enables Cell Ranger HDF5 and AnnData H5AD input and H5AD export. The `plots` feature enables native SVG, PNG and PDF output. Each feature can be enabled separately.

## Input
`--input` accepts a 10x MEX directory, a Cell Ranger `filtered_feature_bc_matrix.h5` file, or an AnnData `.h5ad` file. MEX discovery supports plain and gzipped files. A prefixed matrix uses annotations with the same prefix.

A 10x MEX directory contains

- `matrix.mtx` or `matrix.mtx.gz`
- `features.tsv` or `features.tsv.gz` (fallback: `genes.tsv` / `genes.tsv.gz`)
- `barcodes.tsv` or `barcodes.tsv.gz`

`load` reports all modalities. `qc` processes `Gene Expression` only, records the number of excluded features, and exports the original feature IDs and symbols. Legacy two-column `genes.tsv` rows are treated as `Gene Expression`.

See [AnnData compatibility](docs/ANNDATA_COMPATIBILITY.md) for layer selection and [expression scales](docs/EXPRESSION_SCALES.md) for count provenance.

## Commands
### `load`
Reads input and writes load summary JSON.

```bash
kira-scg load --input /path/to/10x_dir --out stage1.json
```

Options:
- `--layer <LAYER>` selects `X`, `counts`, `layers/<name>`, or `raw` for H5AD.
- `--threads <N>` validates the thread setting for compatibility with the rest of the CLI.

### `qc`
Runs QC/filtering pipeline and writes summary JSON.

```bash
kira-scg qc \
  --input /path/to/10x_dir \
  --out qc.json \
  --min-genes 200 \
  --min-cells 3 \
  --max-mt 0.2 \
  --normalize \
  --scale-factor 10000 \
  --hvg-mode scanpy-seurat \
  --hvg-top 2000 \
  --hvg-bins 20 \
  --pca \
  --pca-components 50 \
  --pca-oversample 10 \
  --pca-power-iters 1 \
  --export-h5ad output.h5ad
```

Notes:
- Use `--cell-qc-tsv cells.tsv` for every input RNA barcode, its pre-filter QC metrics, the keep decision, and the reasons for rejection. The TSV preserves input order and includes rejected cells.
- `--filter-order cells-first` evaluates the gene threshold on retained cells. The default, `simultaneous`, evaluates both masks on the input matrix.
- `--max-mt` uses a fraction from 0 to 1. `--mito-genes` overrides imported `var.mt` flags and prefix matching with a file containing one gene identifier or symbol per line. The H5AD column `pct_counts_mt` uses percentages from 0 to 100.
- See [sample-aware QC](docs/ADVANCED_QC.md) for MAD cutoffs, gene sets, and empty libraries. Input cells with zero counts are dropped by default.
- The default with `--normalize` and the `scanpy` alias now select `scanpy-seurat`. Use `--hvg-mode legacy-dispersion` to reproduce the old dispersion algorithm or `--no-hvg` to skip selection.
- `--hvg-mode seurat-v3` and `--hvg-mode seurat-vst` use raw integer counts before optional normalization. Other HVG modes require normalization. Use `--batch-key` for batch-aware selection.
- [H5AD import and export](docs/ANNDATA_COMPATIBILITY.md) support selecting gene annotations, retaining layers, and resolving metadata conflicts. [Convert Zarr, MuData, and Loom](docs/CONVERSION.md) with the optional Python adapter.
- With normalization enabled, H5AD stores filtered input counts in `layers["counts"]` and log-normalized expression in `X`.
- PCA requires HVG and at least two retained cells. It centers expression implicitly and exports scores, gene loadings, and explained variance in Scanpy-compatible fields.
- `--threads <N>` is supported here too.

### `markers`

```bash
kira-scg markers --input cells.h5ad --layer X --expression-scale log1p \
  --group-by cell_type --method wilcoxon --top 100 --out markers/
```

Both `markers` and `pseudobulk` default to `Gene Expression`. Use `--feature-type` to select another assay.
The default Wilcoxon method is adaptive. For an asymptotic reference comparison, pass `--pvalue-method asymptotic` and align tie and continuity corrections.
The command writes a ranked TSV, a summary, and pipeline provenance.
See [marker discovery](docs/MARKERS.md) and [statistical definitions](docs/STATISTICS.md).
Cell-level comparisons are exploratory. Condition-level inference requires independent biological samples.

### `pseudobulk`

```bash
kira-scg pseudobulk --input cells.h5ad --layer counts \
  --group-by cell_type,sample_id --min-cells 10 --format both --out pseudobulk/
```

The command writes exact integer counts, sample annotations, and an aligned `design.tsv` with replicate diagnostics in `summary.json`.
See [pseudobulk](docs/PSEUDOBULK.md) and [metadata import](docs/METADATA.md).

## Runtime notes
- Set `KIRA_STATS=1` to print per-stage timings.
- The Rust API now owns the validated `kira_scg::Matrix` buffers so normalization can reuse the sparse structure. Convert a `kira_scio::SoaCscMatrix` with `.into()` (copies buffers) and convert back with `.try_into()`. Gene-by-cell CSC uses `u64` offsets, `u32` gene indices, and `f32` values. Exact integer expression is available for rank comparisons and count-based outputs. Statistical moments use `f64`.
- Load summary reports discovered matrix/features/barcodes paths.

The [benchmark guide](docs/BENCHMARKS.md) includes an offline synthetic generator,
public dataset configurations, and measured runtime and peak memory.
[PCA optimization](docs/PCA_OPTIMIZATION.md) documents the projection kernels and NumPy comparisons.
See [scientific validation](docs/VALIDATION.md) for the Python and R comparisons and their limits.

## Golden checks
Use the built-in smoke/golden checker to verify that utility output is still correct on fixed 10x fixtures.

```bash
# regenerate golden files from current behavior
./scripts/verify-golden.sh --update

# run checks and see PASS/FAIL + before/after table
./scripts/verify-golden.sh
```

What it validates:
- `load` summary for clean/dirty fixtures.
- `qc` summary for three scenarios (strict clean, strict dirty, normalize+hvg).
- Stable comparison via normalized fields (`input_dir`, discovered file paths, SIMD backend).

To select a binary explicitly, set:

```bash
KIRA_SCG_BIN=/path/to/kira-scg ./scripts/verify-golden.sh
```
