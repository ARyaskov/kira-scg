# SCTransform v2-style UMI normalization

```bash
kira-scg sct --input filtered_feature_bc_matrix --out sct-results \
  --hvg 3000 --min-cells 5 --pca-components 30 --memory-mib 1024

kira-scg neighbors --input sct-results/embeddings.tsv --out neighbors.json \
  --dims 1:30 --neighbors 20
```

Supply a 10x Matrix Market directory with raw integer UMI counts. For a
real-valued Matrix Market header containing integer literals, use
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
cell and fits two conditional likelihood iterations and a median-bin trend.
R sctransform v2 uses a gamma-Poisson or negative-binomial fit and a
kernel-based trend, with model-estimation subsampling by default.
Numerical results and HVG ranks can therefore differ. The command does
not estimate corrected counts, regress additional covariates or combine
independently fit batches.

- [Hafemeister and Satija, 2019](https://doi.org/10.1186/s13059-019-1874-1)
- [Choudhary and Satija, 2022](https://doi.org/10.1186/s13059-021-02584-9)
- [R sctransform model implementation](https://github.com/satijalab/sctransform/blob/master/R/vst.R)

## Outputs and resource use

The command publishes a new result directory once every requested file
has been written.

| File | Contents |
| --- | --- |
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
