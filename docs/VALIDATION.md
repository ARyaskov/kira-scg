# Scientific validation

The comparisons use the public CLI and read its persisted output. The local
reference environment was macOS arm64, Python 3.12, Scanpy 1.11.5,
AnnData 0.12.10, SciPy 1.18.1, scikit-misc 0.5.3, R 4.6.2, Seurat 6.0.1,
and Presto 1.1.0. Python versions are pinned in
[requirements-interop.txt](../tests/requirements-interop.txt). See the
[CI reference job](../.github/workflows/ci.yml) for R packages.

## Public PBMC3k comparison

The public 10x PBMC3k archive has 2,700 cells, 32,738 features and
2,286,884 nonzero values. Keeping genes detected in at least one cell
leaves 16,634 genes. Both independent readers checked cell and gene
order and every retained count against the original MEX. Scanpy also
checked library sizes, detected genes and mitochondrial percentages.
The normalization target was 10,000, followed by natural log1p.

| Reference | CLI HVG mode | Shared genes among 2,000 | Maximum absolute log1p difference |
| --- | --- | ---: | ---: |
| Scanpy seurat | scanpy-seurat | 2,000 | 4.77e-7 |
| Scanpy seurat_v3 | seurat-v3 | 1,988 | 4.77e-7 |
| Seurat FindVariableFeatures vst | seurat-v3 | 1,986 | 3.30e-7 |

The observed VST score deviations relative to Scanpy had a median of
0.0142% and maximum of 1.9990%. The Rust fit evaluates local polynomials
directly. The reference defaults interpolate the fitted surface. See
[HVG methods](HVG.md) for the estimator and batch ranking. The PBMC3k
checks require exact membership in dispersion mode and at least 95%
overlap in VST mode. The latter is a regression threshold for this dataset.
The scores and membership differences should be considered when replacing
an existing pipeline near a selection cutoff.

Extract the [verified 10x archive](BENCHMARKS.md#public-inputs) into
`target/pbmc3k`. Use the SHA-256 listed in the benchmark guide. The
optional public-data checks run without downloads once the archive is
extracted and the reference environments are available.

```bash
cargo build --release --locked
for mode in scanpy-seurat seurat-v3; do
  target/release/kira-scg qc --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
    --min-genes 1 --min-cells 1 --max-mt 1 --normalize --hvg-mode "$mode" \
    --hvg-top 2000 --threads 4 --out "target/pbmc3k/$mode.json" \
    --export-h5ad "target/pbmc3k/$mode.h5ad"
done
python tests/pbmc3k_scanpy.py target/pbmc3k
Rscript tests/pbmc3k_seurat.R target/pbmc3k
```

## Controlled comparisons

| Test | Independent check |
| --- | --- |
| scientific_interop.py | Scanpy RNA-only QC and normalization on mixed RNA and antibody data, exact tied Mann-Whitney tails by exhaustive SciPy permutations, sample design, ID and layer preservation |
| advanced_qc.py | Independent QC calculations, zero libraries, sample-specific thresholds and gene sets |
| hvg_scanpy.py, hvg_batch.py | Scanpy dispersion scores and selection, missing genes within batches, VST masks, batch counts and median ranks |
| hvg_seurat.R | Seurat VST selection and direct R LOESS on the input counts |
| markers_interop.py | Scanpy and SciPy scores, p-values, U, AUROC and fold changes where defined |
| markers_interop.R | Seurat NormalizeData and FindMarkers, log2 fold changes, adjusted p-values, base R and Presto |
| h5ad_interop.R | H5AD reading with zellkonverter, Seurat conversion and exact AggregateExpression sums |
| pca_interop.py | NumPy SVD, principal angles, orthogonality, explained variance and reconstruction, including a partial score block |
| input_10x.py, h5ad_interop.py, convert_interop.py | MEX, 10x HDF5, AnnData layers, nullable annotations and counts from converted Zarr, MuData and Loom |

On the controlled VST fixtures the selected sets matched exactly. Relative
deviations from interpolated scores reached 2.8628% in the two-batch Scanpy
comparison and 4.4584% in the Seurat comparison. The direct LOESS controls
use a tolerance of 2e-5. The exact and Monte Carlo Wilcoxon modes have
different null calculations from asymptotic references. The comparisons
match each reference's continuity and tie options. For a single detection
in a group of 10 against 990 other cells the exact upper tail is 0.01.

The PBMC3k exercise covers preprocessing. Marker and pseudobulk comparisons
use controlled fixtures. These checks do not establish general biological
validity, adequate replication, or equivalence on other tissues, hardware or
package versions.
