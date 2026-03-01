# Pipeline Specification for kira-scg

## Pipeline Overview
The pipeline is a strictly ordered sequence of transformations over a sparse gene-by-cell count matrix. The global invariants are:
- Rows index genes, columns index cells.
- All counts are non-negative and stored as `float32`.
- All index arrays are zero-based and validated against declared dimensions.
- The pipeline is deterministic given identical inputs and parameters.

Input assumptions:
- A valid 10x-style MTX bundle is provided.
- Features and barcodes match matrix dimensions.
- Matrix is in coordinate form with 1-based indices.

## Stage-by-Stage Description

### 1. Input loading and parsing
**Purpose**
- Load the 10x MTX bundle and construct the initial sparse matrix.

**Inputs**
- `matrix.mtx(.gz)`, `features.tsv(.gz)`, `barcodes.tsv(.gz)`.
- Dimensions: `n_genes x n_cells`.

**Processing**
- Parse features and barcodes.
- Stream-parse MTX in coordinate format.
- Build CSC via column histogram and prefix sums.
- Validate indices and dimensions.

**Outputs**
- `Dataset` with CSC matrix, gene metadata, and cell metadata.
- Guarantees: valid CSC, consistent dimensions, deterministic ordering of input rows.

**Failure modes**
- Missing files, invalid MTX header, mismatched dimensions, or out-of-bounds indices.

---

### 2. Initial QC metric computation
**Purpose**
- Compute baseline cell- and gene-level statistics before filtering.

**Inputs**
- CSC matrix, gene annotations.
- Dimensions: `n_genes x n_cells`.

**Processing**
- For each cell: total counts, number of expressed genes, mitochondrial fraction.
- For each gene: number of expressing cells.

**Outputs**
- `CellQC` and `GeneQC` metrics.
- Guarantees: per-cell and per-gene metrics align with the unfiltered matrix.

**Failure modes**
- None beyond invalid dimensions or metadata lengths.

---

### 3. Cell- and gene-level filtering
**Purpose**
- Remove low-quality cells and lowly expressed genes.

**Inputs**
- `CellQC`, `GeneQC`, filtering thresholds.

**Processing**
- Build boolean masks for cells and genes.
- Build index maps via prefix sums.
- Rebuild CSC by selecting kept rows and columns.

**Outputs**
- Filtered `Dataset` with updated matrix, genes, and cells.
- Guarantees: order preserved for retained cells and genes.

**Failure modes**
- None beyond invalid masks or index maps.

---

### 4. Post-filter QC recomputation
**Purpose**
- Recompute metrics on the filtered matrix for export and downstream use.

**Inputs**
- Filtered `Dataset`.

**Processing**
- Repeat Stage 2 metrics on the filtered CSC.

**Outputs**
- `CellQC`, `GeneQC` aligned to filtered data.

**Failure modes**
- None beyond invalid dimensions.

---

### 5. Library-size normalization
**Purpose**
- Normalize counts to a fixed library size and apply log1p.

**Inputs**
- Filtered CSC matrix.
- Scale factor.

**Processing**
- Compute per-cell totals.
- Scale each non-zero value by `scale_factor / total`.
- Apply log1p in-place.

**Outputs**
- Normalized CSC matrix (values replaced in-place).

**Failure modes**
- Invalid scale factor or NaN propagation in input data.

---

### 6. Highly Variable Gene (HVG) selection
**Purpose**
- Select genes with high biological variability.

**Inputs**
- Normalized CSC matrix.
- HVG mode and parameters.

**Processing**
- Compute per-gene mean and variance via row-sorted COO and Welford's algorithm.
- Scanpy mode: dispersion, log-mean binning, within-bin z-scores.
- Kira mode: LOESS fit on log-mean/log-variance and residual ranking.

**Outputs**
- `HVGResult` with boolean mask and ranking.

**Failure modes**
- Degenerate data (e.g., all-zero genes) may reduce the effective HVG set.

---

### 7. Final data materialization
**Purpose**
- Build dense HVG-restricted matrix and compute PCA if requested.

**Inputs**
- Filtered, normalized dataset.
- HVG selection and PCA parameters.

**Processing**
- Dense row-major HVG matrix of shape `n_cells x n_hvg`.
- Feature centering by HVG means.
- Randomized SVD with fixed RNG seed.

**Outputs**
- `PCAResult` with scores, components, and explained variance.

**Failure modes**
- Missing HVG selection or invalid PCA parameters.

---

### 8. Export to AnnData (`.h5ad`)
**Purpose**
- Materialize a Scanpy-compatible HDF5 file.

**Inputs**
- Filtered dataset, QC, HVG, PCA, and pipeline configuration.

**Processing**
- Convert CSC to CSR and write `X` with AnnData attributes.
- Write `obs` and `var` as DataFrame groups with `column-order` attributes.
- Write `obsm/X_pca` if present.
- Write minimal `uns/kira_scg` metadata.

**Outputs**
- `.h5ad` file compliant with AnnData sparse and DataFrame contracts.

**Failure modes**
- Unavailable HDF5 backend or I/O errors.

## Data Flow and Contracts
- Loading and QC are lossless with respect to matrix values.
- Filtering is lossy and reduces the matrix dimensions.
- Normalization is lossy and replaces raw counts with log1p-normalized values.
- HVG selection is lossy in the sense of selecting a subset for PCA.
- Export preserves all retained data and metadata in AnnData structures.

## Complexity Summary
- Loading and CSC build: O(nnz)
- QC: O(nnz)
- Filtering and CSC rebuild: O(nnz)
- Normalization: O(nnz)
- HVG statistics: O(nnz + n_genes)
- HVG selection: O(n_genes log n_genes)
- PCA: O(n_cells * n_hvg * (k + power_iters)) with BLAS-backed multiplies
- Export: O(nnz + n_cells + n_genes)

## Determinism and Numerical Stability
- PCA uses a fixed RNG seed and deterministic reductions.
- Floating-point reductions use stable ordering where specified by the pipeline.
- Cross-platform outputs are consistent up to floating-point rounding.

## Intended Downstream Usage
The output is suitable for Scanpy-based analyses, Seurat conversion, and any downstream method expecting normalized expression matrices, HVG annotations, and PCA embeddings in AnnData format.
