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
