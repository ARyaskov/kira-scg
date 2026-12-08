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
accumulator per gene. Analyses requiring gene-major access can build a
`GeneIndex` in linear time. It borrows the source values and stores two machine
words per nonzero plus one offset per gene and an end sentinel. The index is
unnecessary for CSC scans that can accumulate in place.

## Group statistics and effect sizes

A cell belongs to at most one group. Cells missing a grouping key are excluded.
Pairwise comparisons include the specified groups. The reference of a
one-vs-rest comparison contains all other assigned cells. Sample variance,
mean, and detection include implicit zeros, and detection counts nonzero
expression. Reported means are on the stored scale.

The statistics walker uses one gene-major index and a workspace proportional
to the number of groups. Each gene's sparse entries are scanned once and
accumulated by group. Prefix and suffix Chan merges provide the complement of
each group in linear time in the number of groups. This avoids subtracting
nearly equal global and group moments.

For log1p data stored using base `b`, the inverse is `expm1(x * ln(b))`.
Scanpy-style fold change compares `log2(inverse(mean(x)) + pseudocount)`.
Seurat-style fold change compares
`log2((sum(inverse(x)) + pseudocount) / n)`.
On linear scales the inverse is the identity. Seurat's pseudocount is applied
before dividing by each group's size, so unequal group sizes can yield a
pseudocount-induced effect for a gene with no expression in either group.
Effect sizes use all genes by default. Unknown and other transformed scales
support summary statistics but have no defined fold change.
