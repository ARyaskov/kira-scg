# kira-scg

kira-scg is a Rust CLI for preprocessing single-cell RNA-seq count matrices.

It currently covers:
- loading 10x MEX bundles and Cell Ranger feature-barcode HDF5 files
- QC metrics for cells and genes
- cell/gene filtering
- optional normalization (`log1p` after library-size scaling)
- optional HVG selection (`legacy-dispersion`, `scanpy-seurat`, or `kira`)
- optional PCA
- optional AnnData `.h5ad` export

## Requirements
- Rust toolchain with `rustc >= 1.100`
- C compiler and CMake for the bundled HDF5 build with the default features. PCA uses pure-Rust faer.
- Use `cargo build --release --no-default-features` for a sequential CLI with MEX input and JSON output. `threads` enables Rayon, and `hdf5-io` enables Cell Ranger HDF5 input and H5AD output. Each feature can be enabled separately.

## Input
`--input` accepts a 10x MEX directory or a Cell Ranger `filtered_feature_bc_matrix.h5` file. MEX discovery supports plain, gzipped, and prefixed files.

Required dataset members:
- `matrix.mtx` or `matrix.mtx.gz`
- `features.tsv` or `features.tsv.gz` (fallback: `genes.tsv` / `genes.tsv.gz`)
- `barcodes.tsv` or `barcodes.tsv.gz`

`load` reports all modalities. `qc` processes `Gene Expression` only, records the number of excluded features, and exports the original feature IDs and symbols. Legacy two-column `genes.tsv` rows are treated as `Gene Expression`.

## Commands
### `load`
Reads input and writes load summary JSON.

```bash
kira-scg load --input /path/to/10x_dir --out stage1.json
```

Options:
- `--threads <N>`: set Rayon global thread pool size (feature `threads`)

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
- Use `--cell-qc-tsv cells.tsv` for every input RNA barcode, its pre-filter QC metrics, the keep decision, and the two cell filter criteria. The TSV preserves input order and includes rejected cells.
- `--filter-order cells-first` evaluates the gene threshold on retained cells. The default, `simultaneous`, evaluates both masks on the input matrix.
- `--max-mt` uses a fraction from 0 to 1. `--mito-genes` overrides the prefix rule with a file containing one gene identifier or symbol per line. The H5AD column `pct_counts_mt` uses percentages from 0 to 100.
- `scanpy-seurat` implements the single-batch Seurat flavor of Scanpy 1.11.5. `scanpy` remains an alias for `legacy-dispersion`.
- HVG requires `--normalize`. Pass `--no-hvg` to normalize without selecting highly variable genes.
- With normalization enabled, H5AD stores filtered input counts in `layers["counts"]` and log-normalized expression in `X`.
- PCA requires HVG and at least two retained cells. It centers expression implicitly and exports scores, gene loadings, and explained variance in Scanpy-compatible fields.
- `--threads <N>` is supported here too.

## Runtime notes
- Set `KIRA_STATS=1` to print per-stage timings.
- Matrix is stored internally as gene-by-cell CSC (`usize` indices, `f32` values). Duplicate coordinates are summed and explicit zeros are removed. Integer inputs retain exact counts for export and use floating-point expression for downstream analysis.
- Load summary reports discovered matrix/features/barcodes paths.

## Visual Validation (Golden Checks)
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
