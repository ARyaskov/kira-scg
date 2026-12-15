# Scaling, regression and PCA

The `scale::ScaledExpression` operator borrows a gene-by-cell CSC matrix.
It exposes a cells-by-selected-genes view and preserves the supplied feature
order. Select all features, an ordered set of source feature indices, or the
indices from an HVG mask. Its forward and transposed products accept a
single column for vector multiplication or multiple columns for a block
of vectors. `block` and `feature` support bounded materialization.

## Scaling semantics

Scaling uses f64 Welford moments and merges implicit zeros into each
gene's moments. With centering enabled, standardization divides by the
sample standard deviation. With centering disabled, scaling divides by
the root sum of squares divided by the square root of one less than the
number of cells. For fewer than two cells or a zero denominator, the
standardized result is zero. Center-only and identity transforms can
preserve nonzero values when there is a zero standard deviation.

When set, the upper threshold applies after the linear transformation,
including for implicit zeros. The operator stores the transformed implicit
zero per gene and computes a correction for each stored value. An upper
bound of 10 matches the documented default of Seurat 6.0.1 ScaleData.
Selected non-finite input values and non-finite clipping thresholds produce
errors. To disable clipping independently of the other settings, pass
`clip_max: None`. [Seurat FastRowScale](https://satijalab.org/seurat/reference/fastrowscale)

Scaling setup takes two passes over the stored entries. Each product takes
time proportional to the input stored-entry count plus the two axis lengths,
multiplied by the number of right-hand columns. Storage outside inputs and
outputs is linear in the feature count per active worker. Both PCA and
scaling keep the default expression storage sparse.

## Regression

`scale::RegressedExpression` accepts numeric vectors and encoded categorical
covariates in dataset cell order. Categorical codes are nonnegative and
`-1` denotes a missing code. The smallest present code is the reference
when an intercept is enabled. Optional numeric standardization centers
numerical covariates when an intercept is present. Missing values may
produce an error, exclude a covariate, or use the observed numeric mean
or a separate categorical level. A numeric covariate with no finite
values under the imputation policy is excluded.

Thin SVD estimates the numerical rank and retains an orthonormal basis
for the design space. All genes reuse this basis. The estimator computes
ordinary least-squares residuals without forming or inverting normal
equations. Regression diagnostics include numerical rank, the rank
threshold, encoded columns, exclusions, and residual sample variances.

For unclipped products, residualization is applied as a low-rank correction
to the sparse operator. When clipping is enabled, an exact row buffer
reconstructs residuals, scales them and clips them before multiplying.
Clipping can therefore take considerably longer. Setup evaluates residual
means, variances and transformed energy over the full cell-feature rectangle
with one row of workspace. With rank `r`, this takes time proportional to
`cells * selected_genes * (r + 1)` beyond design decomposition and sparse
projection. Persistent projection storage is proportional to
`r * (cells + selected_genes)`. A rank-relative roundoff guard prevents
numerical residuals of fully fitted features from being amplified by
standardization.

## PCA

The existing `run_pca` retains its centered-only operator, seed and defaults.
`run_operator_pca` accepts either scaling operator, with configurable seed,
component count, sketch width, power iterations, score weighting, and a PCA
workspace estimate limit. Exact mode materializes the full transformed
matrix after the workspace check and uses a thin SVD. Randomized mode only
materializes skinny sketches. Use exact mode for reference cases when the
dense workspace fits the configured budget. The estimate includes
simultaneous PCA matrices and decomposition workspace but excludes storage
owned by the input and allocator bookkeeping.

The integrated workflow calls `run_krylov_pca` by default. It keeps each
orthonormal basis from the initial draw and the power iterations, applies
QR to the combined matrix, then projects and solves the reduced SVD. With
block width W and P iterations the combined width is W times (P + 1). If
that exceeds the smaller dimension or the workspace estimate exceeds
the budget, only the final block is used. The `sketch_columns` diagnostic
records the actual width, or zero in exact mode. Checkpoints distinguish
the solver and, for Krylov, the workspace limit.

Results expose singular values, squared singular values divided by
`cells - 1`, ratios relative to the transformed matrix's Frobenius energy,
and their cumulative sum. If clipping leaves nonzero column means, these
values describe the SVD of that clipped matrix without recentering.
Weighted scores multiply the cell singular vectors by their singular values.
Loadings are component-major. `top_genes` returns source indices sorted by
loading magnitude in each direction. Diagnostics cover the numerical rank
among returned components, loading orthogonality, and relative reconstruction
error in Frobenius norm.

## Validation

`cargo test --locked --test scale_pca` compares forward and adjoint products
with dense multiplication, checks imputation and degenerate cases, and tests
exact and randomized PCA against singular values and absolute leading
subspace overlap from NumPy 2.5.2. The same suite checks OLS residuals and
effective rank against a rank-deficient reference with a duplicated numeric
column and a two-level categorical covariate. The fixture below reproduces
the NumPy constants.

```python
import numpy as np

x = np.array([
    [0, 1, 0, 2], [4, 1, 0, 1], [0, 1, 0, 2],
    [0, 1, 6, 0], [1, 1, 0, 4], [1, 1, 0, 0],
], dtype=float)
i = np.arange(len(x))
d = np.column_stack([np.ones_like(i), i, i * 3, i >= 3])
coef, _, rank, _ = np.linalg.lstsq(d, x, rcond=None)
residuals = x - d @ coef
print(rank, residuals, residuals.var(axis=0, ddof=1))

chosen = x[:, [2, 0, 3]]
z = np.minimum((chosen - chosen.mean(axis=0)) / chosen.std(axis=0, ddof=1), 0.8)
u, s, vt = np.linalg.svd(z, full_matrices=False)
print(s, s**2 / np.linalg.norm(z)**2, vt[0])
```

These synthetic cases exercise the documented formula and OLS and SVD
oracles. The tests do not establish full Seurat compatibility or
large-dataset regression performance.
