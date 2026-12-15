# Analysis compatibility and measurements

> Historical baseline through 1f8977f. See [current Seurat and Python
> comparisons](SEURAT_VALIDATION.md) for the new defaults, updated results
> and the remaining differences. Use the earlier revision to reproduce
> the measurements below.

These measurements use the [native PBMC3k workflow](ANALYSIS.md).
The independent end-to-end test **fails** its clustering target. The
same-graph community comparison and the end-to-end comparison use
different inputs. Neither is a Seurat runtime result.

## Seurat comparison and evidence

Seurat 6.0.1 is the target of the optional R script and the existing CI
pin. Rscript and the required R packages were unavailable on the test
host. The constructor source check used SeuratObject main, without a
pinned runtime. The following results come from independent numerical
references, the Rust CLI and controlled tests.

| Seurat operation | kira-scg behavior | Measured agreement or open verification |
|---|---|---|
| CreateSeuratObject and subset | Configurable order and strict bounds | All 2,638 barcodes and 13,714 feature IDs in order, 2,238,732 nonzero counts exact against original MEX. Maximum mitochondrial fraction error 1.86e-9 versus SciPy. |
| LogNormalize | log1p of scaled counts | Maximum absolute error 3.31e-7 or less, mean 3.09e-9, maximum relative error 1.16e-7 on nonzeros. |
| FindVariableFeatures VST | Count-based local fit | 1,998 of 2,000 shared with Scanpy, Jaccard 0.99800, standardized variance Spearman 0.999926, maximum difference 0.20885. Direct local fitting and reference LOESS interpolation can change ranks near the threshold. |
| ScaleData | Implicit centering, sample SD, upper clip at 10 | On the same genes, maximum mean and SD errors 1.36e-8 and 1.03e-8. The dense reference minimum was -10.348. Dense versus operator products tested. |
| ScaleData with covariates | SVD-based OLS, exact clipping | NumPy synthetic rank-deficient case checked. R comparison pending. |
| RunPCA | Weighted randomized SVD, optional exact SVD | Top-10 loading space overlap 0.98611, maximum angle 16.11 degrees. Top-10 singular error below 0.97%, all 50 below 3.62%. Relative reconstruction error 0.92791 versus 0.92618 for LAPACK. |
| FindNeighbors | Exact KNN and pruned SNN | Recall 1.0, maximum distance error 1.43e-14 or less. All 194,148 directed SNN entries and degrees agreed, maximum weight error 2.76e-8 or less. One connected component. |
| Approximate search | HNSW, separate from Seurat's default backend | On the first ten native PCs, recall@20 was 0.999962 for seeds 42, 43 and 44, excluding self. |
| FindClusters | Louvain and Leiden | On identical SNN, NetworkX single start versus native ten starts yielded 9 groups each, ARI 0.94717, NMI 0.95133, modularity 0.87619 and 0.87789. [igraph fixture results](GRAPH.md#independent-clustering-validation) include CPM differences. |
| RunUMAP | Separate cosine fuzzy graph | Edge Jaccard 1.0 versus umap-learn, maximum weight error 1.76e-6. Trustworthiness@15 0.97064 versus 0.97065. Independent continuity 0.98461. |
| RunTSNE | Exact or two-dimensional Barnes-Hut | Barnes-Hut trustworthiness@15 0.98431 versus scikit-learn 0.98444. Recall@15 0.45770 versus 0.45972. Matched 500 iterations, perplexity 30, learning rate 200, PCA initialization. Native convergence trajectory equivalence remains unverified. |
| FindAllMarkers | Wilcoxon, tied ranks, positive, Bonferroni | [Direct comparison](DIRECT_REFERENCE.md) of 180 rows on native labels. Detection and AUROC exact, log2 effect error below 5e-15. Compared 169 p-values above the underflow threshold. |
| RenameIdents and annotation | Manual names and signed signature scores | Eight assigned groups including two NK calls and one additional ambiguous group. No independent cell identity truth. CD8 and memory CD4 identities were not resolved reliably. |
| Visualization and interchange | Native SVG, PNG and H5AD | 32 figure files in the default example. AnnData readback and in-place SciPy CSR operations checked. Arbitrary Seurat objects, native RDS, complete third-party field preservation and plotting parity are unsupported. |

### Independent end-to-end evaluation

`analysis_end_to_end.py` reads raw MEX, computes QC, Scanpy VST and
normalization, exact LAPACK PCA, Euclidean distances, SNN by sparse
incidence multiplication and NetworkX Louvain. Each diagonal loop
contributes once to CSR degree, so its undirected NetworkX weight is
halved. The reference chooses the largest modularity across seeds 42
through 51 before inspecting native labels. SciPy midranks and tie
correction supply the independent marker ranking. Maximum-overlap
one-to-one assignment matches groups. Missing groups contribute zero.

- **ARI 0.82674 versus target 0.90**, NMI 0.87858. The best reference
  start used seed 50 and ten groups. Native sizes were 700, 479, 461,
  344, 304, 163, 141, 32 and 14. The unmatched 117-cell reference group
  split 93 and 24 across two native groups. ARI across reference starts
  ranged from 0.78301 to 0.91464. Picking a seed by ARI would bias the test.
- **Top-20 marker overlap 0.865 versus target 0.80**. In reference order,
  overlap fractions were 1, 0.95, 1, 0.95, 0, 0.90, 0.90, 0.95, 1, 1.
- Repeating with exact Rust PCA gave ARI 0.85722 and overlap 0.860.
  Randomized PCA changes neighbors but does not explain the full gap.
  HVG selection, near-boundary neighborhoods and alternative high-scoring
  partitions remain relevant. No cluster count was imposed.
- With fixed native PCs and seeds 42 through 44, UMAP trustworthiness
  ranged from 0.97064 to 0.97138 and neighborhood recall@15 from 0.3406
  to 0.3473. The other layouts preserved 68.6% and 69.7% of the first
  layout's 15-neighbor sets. A high trustworthiness score alone does
  not establish identical local neighborhoods.

## Runtime and memory

Apple M1 arm64, 8 GiB, macOS 27.0.1. Rust 1.100.1 release, locked
dependencies including faer 0.22.6 and kira-scio 0.3.0. Three fresh
processes per thread count, no warmup, median seconds and maximum
resident memory. Each process reads MEX, runs the default native analysis
including UMAP, annotations, 32 figures, H5AD, tables and a checkpoint.
Optional t-SNE was disabled. Timings include startup and output in wall
time. Stage medians need not add up to the wall median.

| Stage | 1 thread | 4 threads |
|---|---:|---:|
| Load | 0.170 | 0.101 |
| Sequential filtering, QC, VST and normalization | 0.086 | 0.064 |
| Scaling and PCA | 1.419 | 0.503 |
| KNN | 0.046 | 0.016 |
| SNN | 0.015 | 0.016 |
| Clustering | 0.151 | 0.155 |
| UMAP | 4.080 | 4.053 |
| Markers | 0.073 | 0.030 |
| Annotation | 0.016 | 0.016 |
| Serialization and rendering | 0.628 | 0.343 |
| Wall | 6.637 | 5.274 |
| Peak RSS, MiB | 120.00 | 111.38 |

Four-thread median instrumented phases included 23 ms sequential QC/filtering,
1 ms each for retained pre/post QC, 29 ms VST, 3 ms normalization and 11 ms
scaling. The UMAP optimizer is sequential. All TSV hashes agreed across
repeats at fixed settings and checkpoint replay. Across thread counts
only scores and loadings differed, by at most 1.49e-8 and 9.32e-10
respectively, consistent with floating-point reduction order.
The [historical baseline](ANALYSIS_BASELINE.md) used a smaller workload.

### Sparse operator benchmark

Sample retained PBMC3k cells with replacement using seed 42, restrict to
1,000 VST genes and construct a real in-memory CSC matrix at each size.
Report medians of three runs in the same process without separate warmup.
Scaling includes clipped energy and parameter estimation. Product is a
single forward operator application to a fixed vector. Both exclude
fixture generation, which is included in peak RSS. Repeated cells model
storage and operator work only. These timings do not predict graph,
clustering or layout quality or performance at atlas scale.

| Cells | Stored values | Scale, ms | Product, ms | Peak RSS, MiB |
|---:|---:|---:|---:|---:|
| 2,700 | 287,155 | 0.703 | 0.387 | 55.45 |
| 10,000 | 1,075,984 | 2.557 | 1.405 | 63.36 |
| 50,000 | 5,389,997 | 12.896 | 7.164 | 96.28 |
| 100,000 | 10,793,342 | 25.866 | 14.855 | 137.50 |
| 500,000 | 53,956,479 | 129.154 | 70.816 | 443.11 |
| 1,000,000 | 107,887,230 | 263.625 | 146.389 | 858.16 |

See [graph benchmarks](GRAPH.md#benchmarks) through 100,000 cells and
[optional t-SNE](EMBEDDING.md#pbmc3k-t-sne-measurements). No equivalent
full Seurat or Scanpy speed comparison, allocation counts, explicit AVX2
or NEON distance benchmarks, or full million-cell workflow was measured.

## Reproduction

Run [the guide](ANALYSIS.md) first. Use Python 3.13 as tested
with the repository reference pins. The measured environment included
AnnData 0.12.10, Scanpy 1.11.5, SciPy 1.18.1, NumPy 2.5.5, h5py 3.16.0,
scikit-learn 1.10.0, NetworkX 3.7 and umap-learn 0.6.0. The direct test
also requires h5dump. Use a fresh directory for every benchmark. The
last Python command intentionally reports failure while ARI is below 0.90.

```bash
M=target/pbmc3k/filtered_gene_bc_matrices/hg19
OUT=target/pbmc3k-analysis
BIN=target/release/kira-scg
cargo fmt --check
cargo clippy --all-targets --all-features --locked -- -D warnings
cargo clippy --no-default-features --all-targets --locked -- -D warnings
cargo test --all-features --locked
cargo test --no-default-features --locked
for f in threads hdf5-io plots; do cargo check --no-default-features --features "$f" --locked; done
cargo build --release --locked
KIRA_SCG_BIN="$BIN" bash scripts/verify-golden.sh
python3 -m venv target/reference-env
source target/reference-env/bin/activate
python -m pip install -r tests/requirements-interop.txt   h5py==3.16.0 scikit-learn==1.10.0 networkx==3.7 umap-learn==0.6.0
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2
python -B tests/analysis_reference.py "$M" "$OUT" --reference-layout
python -B tests/pbmc3k_direct.py "$M" "$OUT" --numpy
python -B tests/analysis_stability.py "$BIN" "$OUT"
for t in 1 4; do
  python -B scripts/benchmark_analysis.py --binary "$BIN" --input "$M"     --out "target/pbmc3k-final-t$t" --threads "$t" --repeats 3
done
cargo build --release --locked --example scale_bench
for n in 2700 10000 50000 100000 500000 1000000; do
  RAYON_NUM_THREADS=1 /usr/bin/time -l target/release/examples/scale_bench "$M" "$n"
done
python -B tests/analysis_end_to_end.py "$M" "$OUT"
```

The RSS command above uses macOS time. Linux users can use `/usr/bin/time -v`.
Run the exact-PCA investigation separately. It also misses the ARI target.

```bash
echo '{"exact_pca":true,"memory_budget_bytes":1073741824,"umap":null,"export_h5ad":false}' > target/exact-settings.json
"$BIN" analyze --input "$M" --coerce-integral-counts --threads 4   --config target/exact-settings.json --out target/exact-pca
python -B tests/analysis_end_to_end.py "$M" target/exact-pca
```

The R workflow was pending at this baseline. The current R and Python
comparisons use maximum-overlap one-to-one cluster matching.
