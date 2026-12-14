# Pipeline Specification for kira-scg

## Data and execution

The internal matrix is an owned, validated gene-by-cell CSC matrix, with `u64` column offsets, `u32` row indices, and `f32` values. Both
axis lengths are limited to the `u32` range.
A dataset owns the matrix, its expression provenance, and axis metadata.
Construction checks CSC dimensions, pointer bounds, gene indices, and finite
non-negative expression.
Duplicate coordinates are summed, explicit zeros are removed, and gene indices
are sorted within each cell. Rust callers can pass raw real CSC buffers through
`Matrix::try_from(CscInput<f32>)`, or use `Dataset::new_integer` for exact counts.

The CLI loads input and builds a validated pipeline plan. The Rust
`pipeline::run(dataset, &plan)` entry point works on an already loaded dataset.
The result owns the filtered data, metrics, optional analysis results and the
summary used by both JSON and H5AD. An explicit `--threads` creates a run-local
Rayon pool. Build with `--no-default-features` for sequential MEX processing
and statistical commands.
With `KIRA_STATS=1`, stage timings go to stderr.

## Stages

1. **Load.** Accept a 10x MEX directory (plain, gzipped or prefixed files) or a
   Cell Ranger feature-barcode HDF5 file or AnnData H5AD with the `hdf5-io`
   feature. Read gene identifiers, symbols, feature types, and barcodes.
   H5AD selection reads the chosen matrix and its own gene axis.
   CSV and TSV annotations are joined to cells by barcode. The `load` report
   includes all modalities and shows Matrix Market header dimensions for MEX input.
   The reader checks the advertised coordinate record count before removing
   zeros or combining duplicates. MEX discovery uses kira-scio. Sorted MEX cell columns
   stream into CSC buffers. A backward jump switches to per-cell assembly. The format adapters preserve count precision and expression
   provenance before constructing the matrix.
2. **Select RNA and compute QC.** Count QC requires a raw count scale. `qc`
   selects `Gene Expression` features and reports the number of other feature
   rows excluded. Legacy two-column
   `genes.tsv` files are interpreted as RNA. Compute per-cell total counts,
   number of expressed genes and mitochondrial fraction. Mark mitochondrial
   genes using an explicit gene list, then imported binary `var.mt` flags,
   then case-insensitive prefixes on IDs and symbols.
3. **Filter.** The default `simultaneous` order calculates cell and gene masks
   from the same input. With `cells-first`, the gene threshold uses retained
   cells. Preserve the relative order of both axes and aligned annotations,
   and recompute QC on the retained raw counts. The report counts failed criteria
   independently, so a cell may contribute to more than one removal reason. The optional
   `--cell-qc-tsv` output lists every input RNA barcode in order, metrics before
   cell and gene filtering, and the corresponding cell filter decisions.
   `--max-mt` ranges from zero to one. The default drops empty libraries.
   [Sample-aware QC](docs/ADVANCED_QC.md) describes the additional criteria.
4. **Normalize.** Optionally scale each cell's counts to `--scale-factor` and
   apply natural-log `log1p`. An empty cell remains zero. The result retains the
   filtered counts when requested in the plan, aligned to the same CSC indices.
   The CLI requests retention for H5AD export. JSON-only normalization skips
   retaining a separate real-valued count buffer and releases integer counts
   after using them. Normalization replaces only the value buffer after validation. A scale that causes
   a stored value to underflow to zero produces an error.
   Integer inputs preserve exact values for H5AD independently of the
   floating-point expression matrix. Provenance records the original count
   encoding and the active expression scale. Normalization rejects an
   already transformed matrix.
5. **Select highly variable genes.** Normalization enables HVG by default.
   `--no-hvg` disables it. The default is `scanpy-seurat`. Use
   `legacy-dispersion` for historical results. The count-based `seurat-v3`
   computation runs before normalization. See [HVG modes](docs/HVG.md)
   for batch aggregation and numerical differences.
6. **Compute PCA.** With normalized HVGs and at least two retained cells, randomized PCA
   applies the centered expression matrix through sparse products. The sketch
   width is bounded by the number of selected genes, the number of cells minus
   one, and the requested components plus oversampling. Record the requested
   and returned component counts. The RNG seed is fixed. Floating-point
   reductions can differ slightly with the backend or thread count.
7. **Export.** AnnData `X` uses cell-by-gene CSR, which shares the index layout
   of the transposed internal CSC. `X` stores counts without normalization and
   log-normalized expression with normalization. In the latter case,
   `layers["counts"]` contains the filtered counts. `obs` and `var` carry QC and
   gene metadata, including `pct_counts_mt` on a scale from 0 to 100. When
   computed, PCA goes to `obsm["X_pca"]`, `varm["PCs"]`, and `uns["pca"]`.
   `uns["kira_scg"]` describes applied stages and runtime parameters. Each file
   is built beside its destination and then renamed into place.

## Statistical branches

`markers` groups assigned cells and compares each group to another group or
to the remaining assigned cells. Normalize explicitly where appropriate.
Both statistical branches select a single feature type before analysis.
The marker command uses the active expression scale and all selected features, and
adjusts defined p-values over each contrast before output selection.
See [marker discovery](docs/MARKERS.md) and [statistics](docs/STATISTICS.md).

`pseudobulk` groups cells by categorical metadata and sums raw exact counts.
The sample identity check protects biological replicates, and the output
records every source sample when pooling was explicitly requested.
See [pseudobulk](docs/PSEUDOBULK.md).

## Scaling

Loading, filtering, normalization and basic QC scan the sparse entries.
HVG moments include implicit zeros analytically. Kira's local regression
evaluates a window per distinct mean, so work grows quadratically in the number of
eligible genes at fixed span.

PCA uses sparse products and thin SVD through faer. For `c` cells, `g` selected
genes and sketch width `k`, the dominant dense buffers scale with
`(c + g) * k`. The sparse products scan CSC entries per block of sketch
components, with a scalar path for narrow sketches.
H5AD output retains the existing CSR layout and converts index types for
interoperability.

## Compatibility checks

The CI suite exercises MEX and compressed Cell Ranger HDF5, reads H5AD with
AnnData and zellkonverter, verifies counts and normalized expression through
Seurat, checks Scanpy 1.11.5 HVG and marker parity, and compares PCA to
NumPy SVD. SciPy and Presto provide reference marker tests, and Seurat
provides a reference for pseudobulk counts. Rust CI pins 1.100.0 and
checks the minimal feature configuration. See [benchmarks](docs/BENCHMARKS.md)
for the reference dependencies and measurement procedure.
