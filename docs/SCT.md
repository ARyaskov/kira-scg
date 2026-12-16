# SCTransform v2-style UMI normalization

```bash
kira-scg sct --input filtered_feature_bc_matrix --out sct-results \
  --hvg 3000 --min-cells 5 --pca-components 30 --memory-mib 1024

kira-scg neighbors --input sct-results/embeddings.tsv --out neighbors.json \
  --dims 1:30 --neighbors 20
```

Supply a 10x Matrix Market directory, Cell Ranger HDF5, or H5AD file
with an active raw integer UMI matrix. For a real-valued Matrix Market
header containing integer literals, use
`--coerce-integral-counts`. Apply cell QC before fitting. The command
requires at least two cells and a positive RNA library size for each
cell. Library sizes include all RNA features, including those below the
gene detection threshold. Other feature types contribute neither to
library sizes nor to model fitting.

## Model

For gene `g` and cell `i`, the fitted mean is
`mu[g,i] = L[i] * exp(beta[g])`, where `L[i]` is the RNA library size.
The coefficient of log depth is fixed at one. The variance is
`mu + alpha[g] * mu^2`, where `alpha[g]` is the inverse of the
negative binomial size parameter. Zero overdispersion represents the Poisson limit.

Start with the Poisson rate (gene total divided by total library size).
Genes with mean below 0.001 or sample variance at or below the mean use
the Poisson fit. For the other genes, alternate two conditional likelihood
updates for dispersion and rate. With size `t = 1 / alpha`, the size
score sums the following terms over cells with counts `y` and means `mu`.

```text
digamma(t + y) - digamma(t) - log(1 + mu / t) + (mu - y) / (t + mu)
```

Solve on a log scale between 1e-8 and 1e6. A positive score at the upper
bound gives the Poisson limit. Only finite positive dispersion estimates
contribute to the trend. Apply that trend to all genes eligible for
dispersion fitting, including individual boundary estimates. If no positive
estimate exists, keep the Poisson model.

For the remaining genes, fit a robust abundance trend on
`log(1 + mean * overdispersion)` versus log mean. Order genes by mean,
form consecutive bins with roughly 64 genes, and interpolate between
bin medians with constant extrapolation at the edges. Fit each intercept
by solving the likelihood score for its regularized dispersion. With
zero dispersion the fit reduces to `exp(intercept) = T / sum(L)`.

Use `--kernel-trend` to smooth both dispersion and intercept over the
log of the shifted geometric mean, the approach used by SCTransform v2.
The native fit uses all eligible observations, rejects outlier parameters
in shifted abundance bins and evaluates a Gaussian trend with a binned
Sheather–Jones bandwidth estimate. Degenerate bandwidth calculations use a
normal-reference estimate or pool identical abundances. The native
optimizer trains on all eligible cells and genes. Seurat's default fit can
subsample both axes. The default retains the median-bin
dispersion trend and refit described above.

Compute Pearson residuals using the fitted means and variances. The
variance in the denominator is bounded below by
`(median positive modeled count / 5)^2`. Clip residuals symmetrically to
`sqrt(number of cells / 30)`, then subtract the per-gene mean of the
clipped values. Use `--min-variance` and `--clip` for explicit bounds.
For ranking, independently cap the original Pearson residuals at
`sqrt(number of cells)`. Rank by their sample variance, with ties broken by feature
ID, and select up to `--hvg` modeled genes.

The method follows SCTransform v2's fixed-depth offset, Poisson exclusion,
abundance regularization and stabilized Pearson residuals. It uses every
cell and fits two conditional likelihood iterations before regularization.
R sctransform v2 uses a gamma-Poisson or negative-binomial fit and a
kernel-based trend, with model-estimation subsampling by default.
Numerical results and HVG ranks can therefore differ. The model uses the
library size offset only. Additional covariates require a separate scaling
step. Use the saved models for common-depth correction across batches.

- [Hafemeister and Satija, 2019](https://doi.org/10.1186/s13059-019-1874-1)
- [Choudhary and Satija, 2022](https://doi.org/10.1186/s13059-021-02584-9)
- [R sctransform model implementation](https://github.com/satijalab/sctransform/blob/master/R/vst.R)

## Outputs and resource use

The command publishes a new result directory once every requested file
has been written.

| File | Contents |
| --- | --- |
| `model.json` | Versioned fit with the RNA feature universe, model parameters and correction depth. |
| `corrected/` | Corrected UMI counts, their log1p values and both axes. |
| `genes.tsv` | Modeled genes in input feature order, with detection counts, fitted natural-log intercept, initial and regularized inverse size, output residual mean and variance, ranking variance, and optional one-based HVG rank. |
| `residuals.tsv` | Centered residuals, with selected features in rank order and cell columns in input order. Use the transpose for tools that expect observations in rows. |
| `summary.json` | Method, dimensions, effective model bounds and input count provenance. |
| `embeddings.tsv` | Optional variance-weighted PC scores, with cell IDs in input order. |
| `pca.json` | Optional singular values, explained variance and PCA diagnostics. |

PCA runs on the selected centered residuals with no gene-wise variance
rescaling. It uses the native randomized PCA engine with a fixed seed and
retains up to the requested number of components, bounded by the number
of selected features and one less than the number of cells.

Fitting requires sparse storage proportional to the number of nonzero
counts and visits implicit zeros in the residual calculation. The
residual table is streamed. Optional PCA allocates a dense matrix for
selected features with a separate workspace estimate. `--memory-mib`
bounds estimated transformation data and PCA workspace after the MEX
reader returns. The loader's peak and process-wide RSS are outside that
estimate. For larger inputs, use fewer HVGs or fit without
`--pca-components` and use the streamed residual table in an external
PCA implementation.

## Corrected UMI counts and reuse

The fit writes `model.json` with a schema version, RNA feature IDs, the
depth correction target, and each modeled gene's rate, overdispersion,
residual center and optional HVG rank. It also writes a distinct
`corrected/` MEX bundle with exact nonnegative integer counts and a
`log1p.mtx` companion on the same feature and cell axes. The source counts
are untouched. The corrected matrix covers all modeled genes.

Compute the unbounded Pearson residual from the observed count, its original
depth and the fitted model. At the correction depth, multiply that residual
by the target-depth standard deviation and add the target-depth mean. Round
to nearest integer with ties to even and set negative values to zero. The
correction uses neither the clipping nor the variance floor of the scaled
expression output. The single-fit default targets the exponential of the
median log depth.

For pooled marker comparisons across batches, save the fit for each batch
and create a JSON manifest. Prefix barcodes with the batch identity before
combining inputs when the same barcode occurs in multiple batches. Paths
can be absolute or relative to the manifest directory.

```json
[
  {"input": "batch-a", "model": "sct-a/model.json"},
  {"input": "batch-b", "model": "sct-b/model.json"}
]
```

```bash
kira-scg sct --recorrect batches.json --out sct-joint
```

As in Seurat's `PrepSCTFindMarkers`, use the minimum observed median RNA
library size across batches as the common target. A single batch reuses
the saved correction target. The command loads each matrix separately,
uses its own saved coefficients, and preserves the order of batches and
cells. Identify genes by stable feature IDs. The input must contain
the same RNA feature IDs as its model, with arbitrary ordering. The
combined matrix uses the union of modeled genes and implicit zeros for
genes without a model in that batch. Its `summary.json` records all observed
median depths and the selected correction depth. Use the `corrected/`
bundle as count input for marker comparisons after joining group metadata by
barcode. The MEX companion `log1p.mtx` stores the corresponding transformed
values for external tools.

Corrected counts follow the same equation as `sctransform::correct_counts`.
Model coefficients and corrected counts can differ from end-to-end Seurat
SCTransform fits. Model files are native JSON and contain fitted parameters,
without raw counts or a Seurat R object.

## Seurat 6.0.1 validation

On all 2,700 PBMC3k cells, the kernel trend and Seurat selected 1,967
common genes out of 2,000. Median Pearson correlation of the centered
residuals on those genes was 0.999989 (fifth percentile 0.999922), with
RMSE 0.030956. The previous median-bin fit shared 1,945 genes on this
input. The same kernel settings on the 2,000-cell PBMC68k sample gave
1,918 of 2,000 common genes, median residual correlation 0.999999 and
RMSE 0.015536 against the existing [cohort reference](COHORT_VALIDATION.md).
The previous median-bin fit shared 1,911 genes there.
Seurat used sctransform 0.4.3 with its native fallback and emitted
fitting warnings. The native kernel run includes all eligible genes and
cells, while Seurat can subsample during estimation.

| Independent fits | Genes | Entries differing / nonzero in either | Count RMSE | Max absolute error |
|---|---:|---:|---:|---:|
| Full fit | 12,572 | 78,037 / 2,234,640 | 0.063969 | 46 |
| Recorrected halves | 11,766 | 17,413 / 2,227,043 | 0.026303 | 18 |

Count RMSE includes implicit zeros. The second experiment uses alternating
input columns as two computational batches. The observed medians were
2,191 and 2,212 UMI. Both implementations used 2,191 for recorrection.
Passing the native model parameters to `sctransform::correct_counts` gave
zero differences on modeled features. This separates correction arithmetic
from coefficient fitting. The split does not represent independent donors.

Run the following with the PBMC3k MEX path in `MEX`, the release binary
in `BIN` and an absolute output directory in `OUT`.

```bash
Rscript --vanilla tests/sct_reference.R "$MEX" "$OUT/sct-r" fit
Rscript --vanilla tests/sct_reference.R "$MEX" "$OUT/sct-r" prep
"$BIN" sct --input "$MEX" --out "$OUT/sct" --coerce-integral-counts --kernel-trend --hvg 2000
for k in 1 2; do
  "$BIN" sct --input "$OUT/sct-r/source$k" --out "$OUT/fit$k" \
    --coerce-integral-counts --kernel-trend --hvg 2000
done
python3 - "$OUT" <<'PY'
from pathlib import Path
import json
import sys
out = Path(sys.argv[1]).resolve()
models = [{"input": str(out / f"sct-r/source{k}"), "model": str(out / f"fit{k}/model.json")}
          for k in (1, 2)]
(out / "models.json").write_text(json.dumps(models))
PY
"$BIN" sct --recorrect "$OUT/models.json" --out "$OUT/prepared" --coerce-integral-counts
Rscript --vanilla tests/sct_correction_reference.R "$OUT/models.json" "$OUT/prepared"
Rscript --vanilla tests/sct_compare.R "$OUT/sct-r" "$OUT/sct"
Rscript --vanilla tests/sct_compare.R "$OUT/sct-r" "$OUT/prepared" prepare
```
