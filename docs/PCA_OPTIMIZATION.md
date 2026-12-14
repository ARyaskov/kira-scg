# Sparse PCA projection

The randomized range finder, seed, power iterations, thin QR and SVD, and
output axes are shared with the existing PCA. Centering remains implicit in
both products. The centered total sum of squares uses per-gene Welford moments
and incorporates implicit zeros analytically. This avoids cancellation when
expression is nearly constant.

Each wide sketch projection traverses CSC once per block of four components.
Forward projection packs only the selected-gene weights. Transpose projection
borrows the cell weights from their existing columns and uses a four-lane
accumulator per selected gene. Output blocks are disjoint and are eligible
for Rayon parallelism. Sketches narrower than four use the scalar column
kernel. No cell-by-gene expression matrix or full second sketch is allocated
by the blocked kernel. The storage cost per active block is approximately
`4 * n_hvg * sizeof(f64)` in addition to the output sketch.

Score projection uses at most 8,192 cells per double-precision block and
writes directly to the final row-major single-precision buffer. With
`KIRA_STATS=1`, the pipeline reports QR, SVD and score projection separately.
The independent SVD test includes 8,201 cells to exercise a partial block.

## Measured projection changes

This comparison measures the original PCA optimization. Both binaries used
kira-scio 0.1.0. See [current benchmarks](BENCHMARKS.md) for the migration
comparison with kira-scio 0.3.0.

Linux x86-64, Intel Core i7-12700, Rust 1.100.0 release, four threads, 30
components, 10 oversampling columns, and one power iteration. The reference
binary was built from `29f0dd5273afbe6d47a0c9573f298079da5e3c69`. Synthetic
counts use Python's seeded `Random(741)`, each cell has distinct uniformly
sampled genes, and positive counts are uniform integers from 1 to 40.

| Cells | HVGs | Nonzeros | Build | PCA phase (s) | Command wall (s) | Peak RSS (KiB) |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 20,000 | 2,000 | 1,200,000 | Baseline | 0.086 | 0.19 | 60,264 |
| 20,000 | 2,000 | 1,200,000 | Blocked | 0.060 | 0.17 | 55,028 |
| 1,000,000 | 2,000 | 8,000,000 | Baseline | 3.939 / 2.976 | 5.03 / 4.88 | 1,476,296 / 1,477,064 |
| 1,000,000 | 2,000 | 8,000,000 | Blocked | 2.776 / 2.590 | 5.75 / 3.49 | 1,477,388 / 1,477,300 |

These are individual runs on a shared host, with phase timings from
`KIRA_STATS=1` and process measurements from GNU `time -v`. In the
million-cell blocked runs the two forward products took 128 to 165 ms each
and the two transpose products took 55 to 75 ms each. The PCA phase improved
in both observed comparisons. The command-level timings varied and peak
memory was similar. The baseline also used implicit centering and sparse
expression. The remaining PCA time includes QR, SVD, score construction, and
conversion of the result arrays.

Validation compares blocked and scalar products on the same sparse input
and checks nearly constant expression with an analytical sum of squares.
The NumPy SVD integration test uses truncation and a partial final sketch
block, and compares singular values, variance ratios, both score and loading
orthogonality, principal angles, projections, and reconstruction error.
