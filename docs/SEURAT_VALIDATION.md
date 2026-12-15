# PBMC3k validation against Seurat 6.0.1

The default Rust analysis and an independent Seurat run produced nine
clusters each. The adjusted Rand index (ARI) was **0.987704** and normalized
mutual information was **0.982193**. After one-to-one maximum-overlap
matching, 18 of 2,638 cells had different assignments. ARI itself does
not require label matching. The historical Python test still falls short
of its 0.90 threshold. It uses a different community detection objective.

## Controls and attribution

The input was the original [10x PBMC3k MEX](ANALYSIS.md#input-and-analysis),
verified by SHA-256. Each pipeline read the counts independently. Seurat
used Ensembl IDs to preserve identity and gene symbols to identify MT genes.
Both used the same QC bounds, normalization factor 10,000, 2,000 VST genes,
sample scaling with an upper clip of 10, 50 weighted PCs and the first ten
PCs for exact Euclidean neighbors (K=20 including self). SNN pruning used
1/15. Seurat used RANN with zero approximation error, serial Louvain
algorithm 1, resolution 0.5 and ten starts. Seed 42 was fixed before
comparison. These options define the reference, including the exact search.

| Rust pipeline against the same R run | Largest cell angle, PCs 1-10 | KNN recall | ARI |
|---|---:|---:|---:|
| Previous default at 1f8977f | 18.18949 deg | 0.754018 | 0.906455 |
| Previous pipeline with exact SVD | 6.05626 deg | 0.911562 | 0.935630 |
| Updated VST and Louvain with final power iterate | 19.66425 deg | 0.756975 | 0.895479 |
| Updated default with block Krylov PCA | 1.14723 deg | 0.980933 | 0.987704 |
| Updated pipeline with exact SVD | 0.000007 deg | 1.000000 | 1.000000 |

The exact control used native feature selection with no supplied features,
partition or neighbor graph. No dataset IDs, desired cluster sizes or
reference labels enter the Rust numerical methods. The reference cell and
feature counts are assertions in the validation scripts only.

- **VST.** Direct local fitting and identifier tie breaking changed two
  selected genes. Interpolating the quadratic LOESS trend and retaining
  input order for equal exported scores recovered all 2,000. Maximum
  absolute standardized variance error was 2.52e-7. Scanpy selected
  1,999 of these genes.
- **PCA.** The final power iterate lost directions near the truncation
  boundary. Keeping the initial sketch and five power iterates increased
  the projection width from 70 to 420 without changing the random draw.
  The combined basis is used only within the workspace and rank limits.
  Its improvement is also tested on a diagonal matrix with a known spectrum.
- **Louvain.** The previous optimizer scored 0.974696 on the old native
  graph and 0.953838 on the Seurat graph against the serial R optimizer on
  each identical graph. The new method drops the input diagonal from
  degrees and modularity, preserves internal weights on aggregation,
  reproduces serial node traversal and revisits the hierarchy. Rust and R
  scored 1.0 on each of the current native, Seurat and Python graphs with
  identical f32 weights. A separate weighted graph fixture exercises
  this path. Seurat's optional grouping of singleton communities is outside
  the optimizer and remains unsupported. These runs had no singleton groups.

Changing the entire native workflow seed to 43 and 44 gave ARI 0.949807
and 0.953588 respectively against the fixed seed-42 Seurat partition.
The default remained 42. These checks cover one dataset and three seeds.

## Why the earlier ARI was below 0.90

The [historical comparison](ANALYSIS_VALIDATION.md) used Scanpy VST,
dense LAPACK SVD, SciPy and NetworkX. The old default scored 0.826744
against that pipeline. The test retains the diagonal with weight 0.5
because NetworkX counts a loop twice in weighted degree. Seurat serial
Louvain excludes that diagonal. The two choices change the modularity
objective. Different initial orders can also converge to different optima.

| Independent Python graph and ten NetworkX starts | Groups | ARI vs Rust | ARI vs Seurat |
|---|---:|---:|---:|
| Original test with diagonal | 10 | 0.890645 | 0.895707 |
| Same graph with only the diagonal removed | 9 | 0.917755 | 0.922787 |

Both rows maximize modularity over seeds 42 through 51 before comparing
labels. The historical test still **fails** and writes its report before
raising. Seed 50 won the historical objective. Its unmatched group of 117
cells split 88 and 29 between two native clusters. Selecting a start by ARI
would leak evaluation labels into the reference. On the independent graph
without loops, NetworkX and serial Seurat obtained ARI 0.971730. The R
optimizer on that graph scored 0.939166 against the native end-to-end
partition. These controls separate graph changes from optimizer changes.

## Stage checks

| Check | Observed result |
|---|---|
| QC | 2,700 input cells, 13,714 features, 2,638 retained cells, all axes and 2,238,732 nonzero counts identical. Maximum mitochondrial fraction error 1.86e-9. |
| Normalization | Maximum absolute error 3.30e-7 against R. SciPy mean absolute error 3.09e-9 and maximum relative error 1.16e-7. |
| Scaling | Maximum difference 1.02e-6 between R scaled values and the materialized native transform. Independent mean and SD errors below 1.4e-8. R lm.fit rank and residual fixture passed. |
| PCA | Cell subspace overlap 0.999935 against R. Against full LAPACK on matched genes, maximum relative singular error 7.64e-5 for PCs 1-10. Rank-50 relative reconstruction error 0.926429 versus optimal 0.926299. |
| KNN and SNN | On identical coordinates all KNN rows matched, maximum distance error 1.42e-14. All 194,828 directed SNN entries matched with maximum weight error 2.76e-8 and one connected component. Independent end-to-end SNN edge Jaccard 0.935955. |
| Modularity | Native 0.872874002, independently recomputed within 4e-10. NetworkX single start on the same graph gave ARI 0.958059. |
| UMAP | Cosine trustworthiness at 15 was 0.971258 native and 0.971326 Seurat, each against its own PCs. Native continuity 0.985212. Fixed-PC trustworthiness over three seeds ranged from 0.97116 to 0.97208. |
| Optional stages | HNSW recall 0.999962 for three seeds. Barnes-Hut t-SNE trustworthiness 0.984926 native and 0.984228 scikit-learn at 500 iterations. |
| Persistence | Native H5AD validation, AnnData readback and byte-level replay of all stage TSV files passed. |

### Marker ranking and annotation limits

Seurat FindAllMarkers used positive Wilcoxon tests with minimum detection
0.1 and log2 fold change 0.25. With the installed base R fallback, 1,480
of 9,751 returned rows had a reported p-value of zero. R 4.6.2 evaluates
the two-sided approximation using the complement of a rounded CDF. Even
`wilcox.test(101:200, 1:100)$p.value` returns zero here. Sorting these
ties by decreasing fold change as in the earlier test gave **0.461111**
mean top-20 overlap, below 0.80. The output retains these values and the
original ranking metric.

For a comparison of the same statistic, the R script independently
recomputes the two-sided log probability on the Seurat candidate set from
Seurat expression and labels, using midranks, tie correction, no continuity
adjustment and the lower log tail at negative absolute z. Rust also ranks
by log probability. This matched **177 of 180** markers (0.983333).
The Python end-to-end overlap was 0.870 including zero for the unmatched
group. On fixed native groups the direct check covered all 180 effects
and detection fractions, plus 169 representable raw and adjusted p-values.
Maximum log probability error was 3.59e-12.

Matched R marker lists supported B cells (CD79A, MS4A1), monocyte groups
(CD14 and FCGR3A), dendritic cells (FCER1A, CD1C), platelets (GP9, ITGA2B)
and NK cells (GNLY, KLRD1). One CD3D and IL7R positive group remained
ambiguous. Both a CD8A and CCL5 positive group and a GNLY and KLRD1
positive group received NK labels from the example signature panel.
Subtype assignments need independent review. No reference annotations
were used to adjust signatures or partitions. Cluster agreement does
not establish biological ground truth.

## Reproduction

The Rust source was 8d160fc and the validation scripts were 8fac4da.
Tests used Apple M1, Rust 1.100.1, [R 4.6.2](https://cran.r-project.org/bin/macosx/),
[Seurat 6.0.1](https://cran.r-project.org/web/packages/Seurat/index.html),
SeuratObject 5.4.0, Matrix 1.7-6, irlba 2.4.1, RANN 2.6.3 and uwot 0.2.5.
The CRAN SeuratObject binary warned that it was built with R 4.6.0 and
Matrix 1.7-5. The full run completed. The R Wilcoxon backend was base R
without presto or limma. Python used the [pinned environment](../tests/requirements-interop.txt)
with h5py 3.16.0, scikit-learn 1.10.0, NetworkX 3.7, umap-learn 0.6.0
and h5dump for the direct checks. R and Python are validation dependencies.

Follow the [download instructions](ANALYSIS.md#input-and-analysis) to set
`M` to the extracted hg19 directory. Activate the Python environment first.
Use a fresh output directory. The release build here disabled LTO and debug
information and used 16 code generation units. Timing comparisons with the
older build would be misleading.

```bash
export CARGO_PROFILE_RELEASE_LTO=false CARGO_PROFILE_RELEASE_DEBUG=0
export CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2
cargo build --release --locked
export KIRA_SCG_BIN="$PWD/target/release/kira-scg" PYTHON="$(command -v python3)"
OUT=target/pbmc3k-seurat
"$KIRA_SCG_BIN" analyze --input "$M" --out "$OUT" --coerce-integral-counts \
  --threads 4 --seed 42 --signatures signatures/human_pbmc.tsv --plots all --checkpoint
"$KIRA_SCG_BIN" validate --input "$OUT/analysis.h5ad" --out "$OUT-validation"
Rscript --vanilla tests/analysis_seurat.R "$M" "$OUT"
"$PYTHON" -B tests/analysis_reference.py "$M" "$OUT" --reference-layout
"$PYTHON" -B tests/pbmc3k_direct.py "$M" "$OUT" --numpy > "$OUT/direct-reference.json"
"$PYTHON" -B tests/analysis_stability.py "$KIRA_SCG_BIN" "$OUT" > "$OUT/stability.json"
echo '{"exact_pca":true,"memory_budget_bytes":1073741824,"umap":null,"export_h5ad":false}' > "$OUT/exact.json"
"$KIRA_SCG_BIN" analyze --input "$M" --out "$OUT-exact" --coerce-integral-counts \
  --threads 4 --seed 42 --config "$OUT/exact.json"
# This historical gate writes end-to-end.json and exits nonzero below 0.90.
"$PYTHON" -B tests/analysis_end_to_end.py "$M" "$OUT" --cross-graph
```

The R script writes `seurat_session.txt`, `seurat_layout.tsv`,
`seurat_markers.tsv` and `seurat-comparison.json`. Temporary binary
expression buffers are consumed by the AnnData comparator in the same
session. No R conversion of the native H5AD is needed. For the final-iterate
control, use `{"krylov_pca":false}` with the same seed and inputs.
