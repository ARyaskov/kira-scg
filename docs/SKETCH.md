# Disk-backed sketch analysis

```bash
kira-scg sketch index --input filtered_feature_bc_matrix --out rna-index
kira-scg sketch fit --input rna-index --out sketch-fit --cells 1000 \
  --components 20 --features 2000 --leverage-rank 32 --seed 42
kira-scg sketch project --input rna-index --model sketch-fit/model.json \
  --out projected-rna
```

Use a new output directory for each command. The index accepts 10x MEX
with plain or gzip files and exact unsigned integer coordinate values.
Supply `--coerce-integral-counts` for a real Matrix Market banner with
integer literals. Indexing accepts arbitrarily ordered coordinates and
validates dimensions, feature IDs, barcode uniqueness, and count overflow
during duplicate coalescing. The binary file stores its version, dimensions,
and record counts, followed by cell-major (feature index, count) pairs.
Feature annotations and barcodes remain in separate TSV files. Keep the
three index files together.

Index creation makes two source scans and uses two offsets per cell to
place records without a resident expression matrix. It uses sequential
writes when the source is grouped by cell. `DiskMatrix::visit` streams
barcodes and coalesced sparse columns, with the feature axis and only one
count column resident. The index stores all input feature types.
Sketching and projection operate on RNA features.

## Leverage scores and sampling

Calculate log-normalized RNA values with a library size of 10,000. For
each cell compute a row of the expression matrix multiplied by a seeded
Gaussian matrix. The first scan estimates the mean and centered Gram
matrix of these rows. The second scan computes squared lengths after
whitening the nondegenerate directions. These are the row leverage scores
in the randomized range. Their sum is its numerical rank. Exact rank
deficiencies are handled with a truncated eigendecomposition. The
sampling seed determines the Gaussian matrix and an independent seeded
exponential race for weighted sampling without replacement.
Use `--sampling uniform` for a control using the same sample size.
Cells with zero RNA counts are excluded from the fit regardless of method.

`sketch.tsv` records the barcode, score, and selection flag in source
order. Only selected cells are materialized. On them the fit runs
VST feature selection, scaling, PCA, an SNN graph, Louvain clustering and
UMAP. The saved `sketch_coordinates.tsv` contains labels and coordinates.
The portable `model.json` includes feature identifiers, scaling
parameters, PCA loadings and the sketch reference coordinates and labels.

## Projection

Apply the fitted scaling and PCA loadings directly from the sparse disk
rows. Features match by stable identifier, so feature order may differ.
All model features must be available. Library totals still use all RNA
features in the projection input. Use a compatible feature universe for
comparable depths. The command writes `projected.tsv` with all barcodes
in the original order. An empty RNA cell has empty predictions. A reference
cell whose barcode and projected PCs match exactly retains its cluster and
UMAP coordinates. Other cells receive inverse-distance-weighted neighbor
votes and optimize their UMAP coordinates against the fixed learned
reference manifold. Exact PC matches share the full vote weight. Equal
votes prefer the smaller cluster number.

The query UMAP optimizer and the sketch leverage-score estimator differ
from Seurat's implementations. Sketch selection may select different rare
cells at the same seed. Independent comparison should use barcode joins,
clustering agreement, retention of population frequencies, and geometric
comparisons insensitive to the rotation or sign of components.

## Resource planning

After indexing, expression storage stays on disk. Fit keeps its feature
axis, the Gaussian projection matrix, covariance and the chosen sparse
columns in memory. Projection keeps the fitted reference and a single
query column and streams results. Exact reference search costs
O(number of cells * sketch size * number of PCs). The memory budget
checks index offsets, axis validation, per-cell disk buffers, the
leverage workspace, selected expression data, PCA and the graph.
These are workspace checks. They do not cap process RSS. Index
construction over a heavily disordered MEX may incur random writes.

## Seurat validation

The reference script uses Seurat 6.0.1 to run `SketchData` with leverage-score
sampling, fit a sketched PCA and clusters, then use `ProjectData` to
transfer annotations and embeddings to all cells. To compare on PBMC3k,
use the complete input matrix with the original feature and barcode files.

```bash
MEX=target/pbmc3k/filtered_gene_bc_matrices/hg19
OUT=target/p0-validation
mkdir -p "$OUT"
Rscript tests/sketch_reference.R "$MEX" "$OUT/sketch-r"
kira-scg sketch index --input "$MEX" --out "$OUT/sketch-index" \
  --coerce-integral-counts
kira-scg sketch fit --input "$OUT/sketch-index" --out "$OUT/sketch-fit" \
  --cells 600 --components 10 --seed 42
kira-scg sketch project --input "$OUT/sketch-index" \
  --model "$OUT/sketch-fit/model.json" --out "$OUT/sketch-proj"
python3 tests/sketch_compare.py --seurat "$OUT/sketch-r" \
  --fit "$OUT/sketch-fit" --projected "$OUT/sketch-proj"
```

The scorer verifies barcode coverage and requires that the native
projection preserves the exact saved reference labels and coordinates.
It reports score rank correlation, selection overlap, cluster agreement,
and rotation-invariant comparisons between the PCA scores. Held-out
statistics exclude every cell drawn into either method's sketch.

On all 2,700 PBMC3k cells, each workflow sampled 600 cells. They shared
137 selections (Jaccard 0.1289), and the leverage ranks had Spearman
correlation 0.3579. Native leverage scores summed to 32, the requested
randomized range dimension. The native projection preserved all selected
labels and coordinates exactly.

| Population | Cells | Native / Seurat clusters | Cluster ARI | PCA Procrustes similarity |
|---|---:|---:|---:|---:|
| All projected cells | 2,700 | 5 / 8 | 0.6296 | 0.9020 |
| Held out by both sketches | 1,637 | 5 / 8 | 0.6129 | 0.9426 |

The first five canonical correlations of the ten aligned PCA score
dimensions were at least 0.932 for all cells. Agreement declined in the
remaining dimensions. The projections support similar leading expression
directions, with substantial differences in the selected cells and
cluster assignments. The comparison varies both the sketch and the
downstream graph workflow and cannot identify how much each step
contributes to the difference. This run covers one input size and one
seed. It gives no performance estimate for million-cell cohorts.

For a control, reuse the exact 600 cells selected by the native sketch
as Seurat's sketch assay. Keep its PCA, graph, clustering, and projection
settings unchanged.

```bash
Rscript --vanilla tests/sketch_reference.R "$MEX" "$OUT/sketch-fixed-r" \
  "$OUT/sketch-fit/sketch.tsv"
python3 tests/sketch_compare.py --seurat "$OUT/sketch-fixed-r" \
  --fit "$OUT/sketch-fit" --projected "$OUT/sketch-proj" --fixed-selection
```

| Shared-sketch control | Cells | Native / Seurat clusters | Cluster ARI | PCA Procrustes similarity |
|---|---:|---:|---:|---:|
| All projected cells | 2,700 | 5 / 5 | 0.9717 | 0.99992 |
| Held out by the shared sketch | 2,100 | 5 / 5 | 0.9720 | 0.99996 |

Agreement rose sharply with the same sketch cells, including for cells
held out by both methods. This control isolates the change in selection
while preserving the settings of the Seurat workflow. The residual
disagreement includes differences in nearest-neighbor search, clustering
and label projection. This control does not compute Seurat leverage scores.
