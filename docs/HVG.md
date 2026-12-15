# Highly variable genes

`qc --normalize` selects genes with `scanpy-seurat` by default. Use
`--no-hvg` to normalize without selecting genes. The optional
`--batch-key batch` runs HVG selection separately within each category of
the named metadata column before combining results. Supply a category for
every retained cell.

| Mode | Expression scale | Per-batch score |
| --- | --- | --- |
| `scanpy-seurat` | Log1p | Log dispersion standardized in equal-width bins of the log mean |
| `legacy-dispersion` | Log1p | Dispersion standardized in equal-width bins of the log mean on the stored scale |
| `kira` | Log1p | Positive residual above a local linear trend of log variance against log mean |
| `seurat-v3` | Raw integral counts | Direct LOESS, standardized variance after clipping |
| `seurat-vst` | Raw integral counts | Interpolated LOESS, standardized variance after clipping |

`scanpy-seurat` follows the Seurat dispersion flavor in Scanpy 1.11.5
and can include multiple genes at a tied cutoff when used without a batch
key. With a batch key, it removes unexpressed genes before constructing each
batch's bins. It then selects up to `--hvg-top` genes by the number of
batches where each gene was selected, followed by average standardized
dispersion. The legacy and KIRA modes use the same batch aggregation rule with
their own scores. Constant genes are ineligible. The KIRA trend has a common
prediction for genes with identical means and weights each distinct mean by
its number of genes.

`seurat-v3` uses raw retained counts before any requested normalization.
Its trend is a quadratic local fit to `log10(variance)` as a function of
`log10(mean)` for nonconstant genes. The neighborhood span is 0.3, with at
least four candidate points when available, and tricube weights. The fit
falls back to a lower polynomial degree when the neighborhood is singular.
It standardizes each count around the observed mean using the square root of
the fitted variance, clips positive standardized values at `sqrt(n_cells)`,
and divides their squared sum by `n_cells - 1`. Implicit zeros contribute to
both moments and the standardized variance. Each batch needs at least two
retained cells.

The integrated analysis selects `seurat-vst`. This mode evaluates local
quadratic fits and slopes on a subdivided one-dimensional grid, then
interpolates the trend with cubic Hermite polynomials. Small or degenerate
inputs use direct fits. Equal exported f32 scores retain feature order.
The [PBMC3k check](SEURAT_VALIDATION.md) compares scores as well as membership.

The VST scores follow the equations used by Seurat and Scanpy. Both reference
tools use interpolated LOESS by default, so their scores and near-cutoff
rankings can differ from the direct fit. With batches, the final order uses
the median rank among batches in which a gene was selected, then the number of
those batches, following Scanpy's `seurat_v3` flavor. The output
`variances_norm` is the mean score across batches.

Examples with raw integer counts in an H5AD file.

```bash
kira-scg qc --input cells.h5ad --layer counts --batch-key sample_id \
  --normalize --hvg-mode scanpy-seurat --hvg-top 2000 \
  --export-h5ad dispersion.h5ad --out dispersion.json
kira-scg qc --input cells.h5ad --layer counts --batch-key sample_id \
  --normalize --hvg-mode seurat-v3 --hvg-top 2000 \
  --export-h5ad vst.h5ad --out vst.json
```

The Python comparison in `tests/hvg_batch.py` checks Scanpy and the direct
scikit-misc fit on the same counts. It requires Scanpy and its optional
scikit-misc dependency. The R comparison in `tests/hvg_seurat.R` checks
Seurat's VST and the direct R LOESS fit using the same cells and features.
See the reference implementations in
[Scanpy 1.11.5](https://github.com/scverse/scanpy/blob/1.11.5/src/scanpy/preprocessing/_highly_variable_genes.py)
and [Seurat 6.0.1](https://github.com/satijalab/seurat/blob/v6.0.1/R/preprocessing5.R).
