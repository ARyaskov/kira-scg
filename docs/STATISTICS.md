# Sparse statistics

Canonical datasets store genes by cells in CSC order. A stored entry contributes
one observation and one detection. Welford accumulation and Chan merging use
`f64`. Implicit zeros enter as a single zero-valued batch with size equal to the
number of cells minus the number of stored entries. Population variance divides
the centered sum of squares by the observation count. Sample variance divides
by one less and requires at least two observations. An empty sample has no mean
or variance.

HVG keeps its existing output types and variance conventions. Legacy dispersion
and KIRA use population variance. Scanpy Seurat uses sample variance after
back-transforming log1p expression. Accumulation follows CSC order, so the
moment calculation is independent of Rayon thread count. Legacy moments now
round to `f32` after `f64` accumulation, which can change results near a ranking
boundary.

Per-gene moments require a single traversal of the stored entries and one
accumulator per gene. Wilcoxon borrows source values through a compact
gene-major index. Each entry uses two 32-bit indices when both dimensions
fit, with wider positions or cell indices as needed. The CLI limits index
entry storage using `--index-memory-mb` and scans the CSC in consecutive
gene blocks if a single index would exceed that budget. Each block also
needs offsets and a cursor per gene. The Welch CLI scans CSC into bounded
gene-by-group accumulators and skips the gene-major index.

## Group statistics and effect sizes

A cell belongs to at most one group. Cells missing a grouping key are excluded.
Pairwise comparisons include the specified groups. The reference of a
one-vs-rest comparison contains all other assigned cells. Sample variance,
mean, and detection include implicit zeros, and detection counts nonzero
expression. Reported means are on the stored scale.

The statistics walker accumulates a gene's sparse entries by group in cell
order. Prefix and suffix Chan merges provide the complement of each group
in linear time in the number of groups. This avoids subtracting nearly
equal global and group moments.

For log1p data stored using base `b`, the inverse is `expm1(x * ln(b))`.
Scanpy-style fold change compares `log2(inverse(mean(x)) + pseudocount)`.
Seurat-style fold change compares
`log2((sum(inverse(x)) + pseudocount) / n)`.
On linear scales the inverse is the identity. Seurat's pseudocount is applied
before dividing by each group's size, so unequal group sizes can yield a
pseudocount-induced effect for a gene with no expression in either group.
Effect sizes use all genes by default. Unknown and other transformed scales
support summary statistics but have no defined fold change.

## Welch testing

Welch testing compares the difference of stored-scale means to its standard
error, `sqrt(s_A^2/n_A + s_B^2/n_B)`, using Welch-Satterthwaite degrees of
freedom. The calculation scales the two standard-error terms before forming
the degrees of freedom. Student's t survival probabilities provide direct
small-tail evaluation. Two-sided, greater, and less alternatives orient the
difference as group minus reference.

Each group needs at least two observations. A test with one zero variance
and one positive variance is valid. Two zero variances give a zero standard
error and an undefined test, even when the means differ. These rows carry a
status and missing statistic and p-value. SciPy and Scanpy apply different
conventions for some degenerate tests. Nondegenerate fixture expectations use
SciPy's unequal-variance test, including a two-sided p-value near 2.6e-136.

## Wilcoxon rank-sum and AUROC

Wilcoxon uses average ranks for ties and assigns all implicit zeros one
analytical rank block. All one-vs-rest comparisons share a sort for each gene.
Pairwise ranks are computed over only the selected groups because other cells
would change both ranks and tie correction. The signed sparse library function
ranks negative values before zero. Dataset-based ranking uses exact unsigned
integers when available.

The reported U and AUROC are oriented toward the group. AUROC equals U divided
by the number of cross-group pairs and counts ties as half a success. The
normal approximation uses tie correction by default. Its z-score is
uncorrected and the p-value can optionally use a half-rank continuity
correction. With tie correction, entirely tied expression has U equal to half
the pair count and AUROC equal to 0.5, with a zero-variance status and missing
z-score and p-value. Empty groups have no statistic.

`--pvalue-method auto` uses a tied exact null when the smaller group or minority
rank block has at most 256 observations for a two-level gene, the full sample
has at most 16 observations, or at most 12 observations fall outside the
largest tie block. Where exact is unavailable, it uses permutation if the
smaller group has at most eight cells or fewer than five expected observations
outside the largest tie block. It otherwise uses the normal approximation.
For an explicit exact request, the two-level null is hypergeometric.
For more levels, the implementation enumerates feasible per-rank-block counts
weighted by the number of label assignments. It rejects inputs outside its
enumeration limits and reports that permutation is available.

Exact and permutation tails include the observed statistic. A two-sided
p-value is twice the smaller tail, capped at one. Monte Carlo permutation
samples labels without replacement within each draw and adds one to the
numerator and denominator. Its minimum one-sided p-value is
`1 / (permutations + 1)`. This resolution can constrain significance after
correction over many genes. Ranking and adjustment operate on log
probabilities to preserve distinctions below the ordinary floating-point
range. Fixed seeds reproduce the Monte Carlo results within the same release.

## Parallel marker analysis

Threaded builds can process Wilcoxon genes in parallel. Workers have reusable
group and rank workspaces and read the same gene index. Rows are consumed in
gene order after each batch, so the output order and test calculations match
the sequential path. Small datasets or workloads with few genes use one
workspace. Concurrent batches hold approximately 8,192 result rows, in addition
to the workspace arrays. Family-level correction stores log probabilities
across genes for each contrast. With `--top K`, only K complete marker records
per contrast are retained. Unbounded output stores every candidate that passes
the selection filters.

This historical kernel comparison used kira-scio 0.1.0. See
[the million-cell Wilcoxon follow-up](BENCHMARKS.md#million-cell-wilcoxon-follow-up)
for measurements on kira-scio 0.3.0.

For a synthetic million-cell, 2,000-gene, eight-group run with 8 million nonzeros,
the Wilcoxon command took 1.74 s before parallel batching and 1.54 s after it,
with peak RSS of 398,872 and 398,564 KiB. Both commands used four requested
threads, 20 markers per contrast, and produced byte-identical marker tables.
The optimized gene index took 72 ms and the testing batches 71 ms. These are
single timed runs of release binaries on the host described in
[PCA optimization](PCA_OPTIMIZATION.md).
