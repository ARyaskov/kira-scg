# Reference mapping from RNA counts

Use `map-query` to fit a pairwise integration and project a query to a fixed
reference. Run it separately per query batch. References and queries accept
10x MEX, Cell Ranger HDF5, or H5AD with RNA counts and valid feature IDs.
For an H5AD counts layer, pass `--reference-layer counts` or
`--query-layer counts`. The query and reference can share cell barcodes
because the embeddings table uses a separate batch key.

```bash
kira-scg map-query --reference reference-mex --query query-mex \
  --method rpca --reference-metadata annotations.tsv \
  --categorical cell_type --continuous marker_score \
  --fit-reference-umap --save-reference saved-reference.json --out-dir mapped
```

Use `--method cca` for diagonal CCA anchors. The default is reciprocal PCA.
The metadata TSV must contain one row per reference cell and an `id` or
`barcode` column. Leave the value empty when a reference annotation is missing.
Use repeated `--categorical` or `--continuous` flags for multiple columns.

`--fit-reference-umap` learns the reference embedding in its RNA PCA space.
Alternatively pass `--reference-umap ref.tsv` to supply an existing UMAP.
It must contain the same reference cells, keyed by ID, and exactly two
finite coordinate columns. Use a UMAP trained on similar reference PCA
settings. Set `--umap-min-dist`, `--umap-spread`, and `--umap-neighbors` to
match the manifold settings when importing an embedding.

Choose a new file for `--save-reference`. The versioned JSON bundle saves the selected feature axis, standardized
reference expression, annotations and optional reference UMAP. Use
`--reference-model saved-reference.json` in place of reference, reference
metadata and reference UMAP arguments. Reuse the same `--dimensions` and
UMAP settings when applying a saved manifold. Each new query must contain
all selected RNA features. Prepare a new bundle when the feature panel
changes. Keep the original reference counts for reproducibility.

## Matching and correction

1. Match RNA features by exact feature ID. Rank shared features by reference
   VST and keep up to `--features`. Normalize each RNA library to 10,000 and
   apply log1p. Independently center and standardize the expression matrix
   for each batch, with the upper limit of 10 on scaled expression.
2. RPCA fits independent principal component bases and projects each batch
   into the other batch's basis. Match reciprocal nearest cells across the
   two projections. CCA independently standardizes each cell's expression
   profile, decomposes the cross-batch cell correlation matrix and matches
   mutual neighbors on its left and right singular vectors. Both methods
   L2-normalize the coordinates used for reciprocal matching and cap the
   selected dimensions at the available numerical rank.
3. Weight nearby query anchors using a Gaussian kernel and discount pairs
   with greater cross-batch anchor distance. Subtract the weighted batch
   displacement in reference PCA space from the query's projection.
   Reference PCA scores and RNA counts remain fixed.
4. Combine weighted anchor labels or numeric values. Tied class votes leave
   an empty label. The categorical score reports the winning weight and
   includes weight lost to missing labels. The score is not a calibrated
   probability. Continuous values use an average over finite observed
   values, leaving an empty output if there is no observed value.
5. Build the query-to-reference fuzzy neighborhood in corrected PCA
   space. Initialize each query cell from the weighted reference UMAP
   neighbors. Optimize attractive and negative-sampled repulsive terms
   while holding all reference UMAP coordinates fixed.

## Outputs and scope

- `embeddings.tsv` holds reference PCA and corrected query PCA scores under
  batch IDs `reference` and `query`.
- `anchors.tsv` contains reciprocal query/reference cell pairs and their
  mean normalized matching distance.
- `predictions.tsv` contains categorical labels with vote shares and
  continuous estimates in query cell order.
- `features.tsv` records selected feature IDs in model order.
- `umap.tsv` and `reference-umap.tsv` contain projected and fixed reference
  coordinates when UMAP is requested.

These algorithms expose the reference mapping workflow described in
[Seurat's MapQuery documentation](https://satijalab.org/seurat/reference/mapquery).
They define their own anchor scoring, weighting and UMAP optimizer.
Integration can map dissimilar cells when the query contains states absent
from the reference. Inspect anchor distances and scores, and check
known negative populations before using inferred labels. For an alternative
calibration path in a precomputed shared space, see [integrate](INTEGRATION.md).

The selected expression matrices are dense, and CCA forms a dense matrix
with one entry per reference/query cell pair. Mapping is intended for
moderate-sized inputs. The workspace budget covers major mapping buffers
after sparse input loading. It is not a process-wide memory limit. The
bundle does not serialize a Seurat object or an uwot model.

## Seurat comparison

Use the pancreatic-islet donor matrices and author annotations prepared by
the [cohort protocol](COHORT_VALIDATION.md#reproduce). Hold out all cells and
annotations from human2. Prepare the reference using human1. Seurat 6.0.1
computes transfer anchors and predictions separately for RPCA and CCA.
The Seurat MapQuery comparator uses reference PCA anchors and supplies
the fixed UMAP used by both native runs.

```bash
DATA=target/cohort-inputs
OUT=target/p0-validation
BIN=target/release/kira-scg
Rscript --vanilla tests/mapping_reference.R "$DATA" "$OUT/map-r" map human1
for method in rpca cca; do
  Rscript --vanilla tests/mapping_reference.R "$DATA" "$OUT/$method-r" "$method" human1
  "$BIN" map-query --reference "$OUT/$method-r/reference" --query "$OUT/$method-r/query" \
    --method "$method" --reference-metadata "$OUT/map-r/metadata.tsv" \
    --categorical label --continuous depth --reference-umap "$OUT/map-r/reference-umap.tsv" \
    --out-dir "$OUT/$method"
  python3 tests/mapping_compare.py "$OUT/$method" "$OUT/$method-r" \
    "$OUT/map-r" "$DATA/truth.tsv" > "$OUT/$method/comparison.json"
done
```

The continuous endpoint compares transfer of log1p RNA library size. UMAP
scoring compares the nearest labeled reference cells in the shared
two-dimensional manifold. It also checks that the reference coordinates
are unchanged. Only reference annotations enter training. The scorer
counts an empty native prediction as a miss.

On the 1,724 held-out human2 cells, with a 1,937-cell human1 reference:

| Anchor method | Accuracy native / Seurat | Macro F1 native / Seurat | Rare cells correct native / Seurat | Depth Pearson r | Depth RMSE | Nearest reference UMAP label accuracy native |
|---|---:|---:|---:|---:|---:|---:|
| RPCA | 93.62% / 93.50% | 0.7568 / 0.7603 | 31 / 31 of 36 | 0.9480 | 0.1205 | 93.04% |
| CCA | 88.69% / 90.84% | 0.7332 / 0.7308 | 31 / 32 of 36 | 0.8903 | 0.1353 | 86.14% |

Rare types comprise at most 1% of labeled cells in the reference.
Categorical predictions agreed with the matching Seurat anchor method for
98.32% of RPCA queries and 94.78% of CCA queries. Seurat MapQuery with
reference PCA anchors classified 95.65% of query cells correctly. Its
nearest reference UMAP label accuracy was 93.68%. The native and Seurat
projections often chose different nearest individual reference cells
within the fixed manifold. For a reverse split, change the reference argument to `human2` for all
three R commands and repeat in a new output directory. This leaves 1,937
human1 cells as queries.

| Reverse split | Accuracy native / Seurat | Macro F1 native / Seurat | Rare cells correct native / Seurat | Depth Pearson r |
|---|---:|---:|---:|---:|
| RPCA | 91.12% / 92.31% | 0.7374 / 0.8208 | 26 / 29 of 152 | 0.9296 |
| CCA | 88.54% / 88.59% | 0.7117 / 0.7670 | 26 / 29 of 152 | 0.8681 |

Seurat MapQuery with reference PCA gave 92.05% accuracy in reverse.
These directions reuse the same donors. The low rare-type recall in the
reverse split limits conclusions about generalization to new populations.
