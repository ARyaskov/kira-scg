# Pipeline Specification for kira-scg

## Data and execution

The internal matrix is gene-by-cell CSC with `usize` indices and `f32` values.
A dataset owns the matrix and its gene and cell metadata. Construction checks
CSC dimensions, pointer bounds, gene indices and finite non-negative counts.
Duplicate coordinates are summed, explicit zeros are removed, and gene indices
are sorted within each cell.

The CLI loads input and builds a validated pipeline plan. The Rust
`pipeline::run(dataset, &plan)` entry point works on an already loaded dataset.
The result owns the filtered data, metrics, optional analysis results and the
summary used by both JSON and H5AD. An explicit `--threads` creates a run-local
Rayon pool. Build with `--no-default-features` for sequential MEX/JSON processing.
With `KIRA_STATS=1`, stage timings go to stderr.

## Stages

1. **Load.** Accept a 10x MEX directory (plain, gzipped or prefixed files) or a
   Cell Ranger feature-barcode HDF5 file with the `hdf5-io` feature. Read gene
   identifiers, symbols, feature types and barcodes. The `load` report includes
   all modalities and shows Matrix Market header dimensions for MEX input.
   The reader checks the advertised coordinate record count before removing
   zeros or combining duplicates.
2. **Select RNA and compute QC.** `qc` selects `Gene Expression` features and
   reports the number of other feature rows excluded. Legacy two-column
   `genes.tsv` files are interpreted as RNA. Compute per-cell total counts,
   number of expressed genes and mitochondrial fraction. Mark mitochondrial
   genes using `--mito-genes` or case-insensitive prefixes on IDs and symbols.
3. **Filter.** The default `simultaneous` order calculates cell and gene masks
   from the same input. With `cells-first`, the gene threshold uses retained
   cells. Preserve the relative order of both axes and recompute QC on the
   retained raw counts. The report counts failed criteria independently, so a
   cell may contribute to more than one removal reason. The optional
   `--cell-qc-tsv` output lists every input RNA barcode in order, metrics before
   cell and gene filtering, and the corresponding cell filter decisions.
   `--max-mt` ranges from zero to one.
4. **Normalize.** Optionally scale each cell's counts to `--scale-factor` and
   apply natural-log `log1p`. An empty cell remains zero. The result retains the
   filtered counts when requested in the plan, aligned to the same CSC indices.
   The CLI requests retention for H5AD export. JSON-only normalization skips
   the real-valued counts copy and releases integer counts after using them.
   Integer inputs preserve exact values for H5AD independently of the
   floating-point expression matrix.
5. **Select highly variable genes.** Normalization enables HVG by default.
   `--no-hvg` disables it. `legacy-dispersion` (also accepted as `scanpy`) bins
   genes by log mean and standardizes dispersions in log-normalized data.
   `scanpy-seurat` implements the single-batch Seurat flavor of Scanpy 1.11.5.
   `kira` ranks positive residuals of a tricube-weighted local regression.
6. **Compute PCA.** With HVG and at least two retained cells, randomized PCA
   applies the centered expression matrix through sparse products. The sketch
   width is bounded by the number of selected genes, the number of cells minus
   one, and the requested components plus oversampling. Record the requested
   and returned component counts. The RNG seed is fixed. Floating-point
   reductions can differ slightly with the backend or thread count.
7. **Export.** AnnData `X` uses cell-by-gene CSR, which shares the index layout
   of the transposed internal CSC. `X` stores counts without normalization and
   log-normalized expression with normalization. In the latter case,
   `layers["counts"]` contains the filtered counts. `obs` and `var` carry QC and
   gene metadata, including `pct_counts_mt` on a 0–100 scale. When computed, PCA
   goes to `obsm["X_pca"]`, `varm["PCs"]`, and `uns["pca"]`.
   `uns["kira_scg"]` describes applied stages and runtime parameters. Each file
   is built beside its destination and then renamed into place.

## Scaling

Loading, filtering, normalization and basic QC scan the sparse entries.
HVG moments include implicit zeros analytically. Kira's local regression
evaluates a window per gene, so work grows quadratically in the number of
eligible genes at fixed span.

PCA uses sparse products and thin SVD through faer. For `c` cells, `g` selected
genes and sketch width `k`, the dominant dense buffers scale with
`(c + g) * k`. The sparse products scan CSC entries per sketch column.
H5AD output retains the existing CSR layout and converts index types for
interoperability.

## Compatibility checks

The CI suite exercises MEX and compressed Cell Ranger HDF5, reads H5AD with
AnnData and zellkonverter, verifies counts and normalized expression through
Seurat, checks Scanpy 1.11.5 HVG parity, and compares PCA to exact SVD. Rust CI
pins 1.100.0 and also checks the minimal feature configuration.
