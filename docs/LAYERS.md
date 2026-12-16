# Assays and expression layers

A native `.scg` experiment stores several assays. Each assay has an ordered
union of features and cells. Individual layers can use different subsets
and orderings. The experiment also records the global union of cell IDs.
Barcodes are identity keys across assays. Qualify reused barcodes by sample
before import. Features with the same ID in different assays are independent.

Create a JSON array of sources. Resolve paths relative to the manifest.
Use the feature type to extract separate assays from a multimodal MEX.
For H5AD, `source_layer` selects a named matrix. H5AD import also supports
the explicit `scale` declaration described in [expression scales](EXPRESSION_SCALES.md).

```json
[
  {"assay":"RNA","layer":"counts","input":"multimodal","feature_type":"Gene Expression"},
  {"assay":"ADT","layer":"counts","input":"multimodal","feature_type":"Antibody Capture"},
  {"assay":"RNA","layer":"data","input":"analysis.h5ad"},
  {"assay":"RNA","layer":"scale.data","input":"residuals.tsv","signed_tsv":true}
]
```

Use `coerce_integral_counts: true` for raw MEX with an integral-valued real
banner. Signed TSV input has a header with a feature key column followed by
barcodes, then one row per feature ID. Put annotated counts before that
layer so its gene symbols can be reused. Negative scaled values can be
read, split, joined and exported. Count-based operations reject signed values.

```bash
kira-scg layers create --manifest sources.json --out cells.scg
kira-scg layers inspect --input cells.scg
kira-scg layers split --input cells.scg --assay RNA --layers counts,data \
  --groups batches.tsv --out split.scg
kira-scg layers join --input split.scg --assay RNA --layers counts.B,counts.A \
  --name counts --out joined.scg
kira-scg qc --input joined.scg --layer RNA/counts --out qc.json
kira-scg layers export --input joined.scg --assay RNA --layer counts --out exported
```

The group file has two tab-separated columns named `barcode` and `group`.
Every selected cell must have a unique assignment. Splitting replaces each
selected layer with one layer per observed group. Joining replaces the
named inputs with a new layer, retaining assay registry order and inserting
structural zeros for missing features. Overlapping cells, conflicting
annotations, incompatible scales and name collisions are errors. Other
layers remain untouched. Each command requires a fresh output path.

The library entry point is `layers::Experiment`. Shared matrix loaders
accept `--layer ASSAY/LAYER`, defaulting to `RNA/counts` on .scg files.
Use `layers export` to obtain Matrix Market with features, barcodes and a
scale sidecar. Standard MEX readers may ignore the scale sidecar. Only use
count readers for genuine counts.

Storage is gzip-compressed JSON with explicit CSC offsets, row indices,
u64 or f32 values, gene annotations and expression scales. Opening validates
all axes and materializes the experiment in memory. Use the disk index for
streaming large count matrices. The format is specific to kira-scg. It does
not serialize Seurat R objects, arbitrary source metadata columns, images,
reductions or graphs. Attach metadata by cell key for downstream analysis.

## Validation

Run `python3 tests/layers_validation.py BINARY PBMC3K_MEX OUTPUT` with
Seurat 6.0.1. Alternating groups in reversed metadata order produce two
1,350-cell layers. The R oracle splits the same assay with Seurat and uses
`JoinLayers`. Both parts and the joined matrix matched exactly on both axes
and every count. The joined matrix contained 32,738 features, 2,700 cells,
2,286,884 nonzero entries and 6,390,631 UMI. Tests exercise partial axes,
signed values, independent assays, overlap rejection and exact counts above
the integer precision of f32.

Using the joined `.scg` directly as the input to `analyze` and running
`tests/cohort_seurat.R pbmc3k` on the original matrix reproduced the
[cohort comparison](COHORT_VALIDATION.md). All 2,638 retained barcodes,
13,714 feature IDs, library totals, detected-gene counts and 2,000 selected
variable genes agreed. Both methods found nine clusters (ARI 0.980116).
Native H5AD validation also passed.
