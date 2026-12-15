# Standalone expression commands

Each command writes a new output directory. All paths below are examples.
For a count input, use the same QC settings and feature selection as
`analyze` to retain the same axes. A partial JSON configuration is
overlaid on defaults, then explicit CLI arguments take precedence.

## Scaling and PCA

```bash
kira-scg scale --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --out pbmc-scale --hvg-top 2000 --scale-max 10
kira-scg pca --input target/pbmc3k/filtered_gene_bc_matrices/hg19 \
  --out pbmc-pca --hvg-top 2000 --pca-components 50 --seed 42 --checkpoint
kira-scg neighbors --input pbmc-pca/embeddings.tsv --out pbmc-knn.json \
  --dims 1:10 --neighbors 20
```

`scale` calculates per-gene means, sample variances, and transformation
parameters using the sparse operator. Its `scaling.tsv` keeps selected
feature order. The command also emits QC decisions and regression
diagnostics when regression is requested. Set `feature_ids` in the JSON
configuration for explicit feature selection, or `all_genes` for the
whole retained feature axis. Configure scaling and optional exact OLS
regression as described in [Scaling, regression and PCA](SCALING.md).
The operator does not materialize a dense expression matrix.

`pca` adds cell embeddings, feature loadings, explained variance
and projection diagnostics. With HDF5 support it also writes
`projection.h5ad` unless `--no-h5ad` is supplied. Use `--checkpoint`
to write an integrity-checked `projection.bin` and pass that file
to `pca --resume` or `analyze --resume` with compatible projection
settings and original counts. Checkpoints currently require a
non-regressed projection.

## Annotation

```bash
kira-scg annotate --input results/analysis.h5ad --out pbmc-annotations \
  --cluster-key louvain --signatures signatures/human_pbmc.tsv
```

If a separate TSV contains the memberships, supply it with
`--metadata clusters.tsv --cluster-key cluster`. The default metadata
key is `cluster`. For raw input the command log-normalizes the given
cells with the configured scale factor and preserves their identifiers.
Use retained counts when memberships cover a filtered dataset.
Annotation assumes groups are complete and rejects missing
memberships. It writes a JSON with evidence per cluster and a
cell-level TSV with original membership labels and annotation scores.

## H5AD validation and plotting

```bash
kira-scg validate --input results/analysis.h5ad --out pbmc-validation
kira-scg plot --input results/analysis.h5ad --out pbmc-plots --plots all
```

`validate` checks the decoded expression and supported stored analysis
arrays. Its report lists observed shapes and graph entries. Pass
`--metric` for a distance graph whose metric cannot be inferred from
provenance. This is a file schema and alignment check. Independent
scientific comparisons use the reference scripts described in
[Scientific validation](VALIDATION.md).

`plot` uses persisted QC metrics and analysis arrays from a retained RNA
H5AD file. It can use `--cluster-key` to select a metadata column. Without
that flag it tries `louvain`, `leiden`, and `cluster` in order. The JSON
configuration's `plots` section accepts the options in [Native analysis
figures](PLOTS.md). Plotting marker results from the integrated analysis
requires that analysis to render them directly. A standalone H5AD plot
can render expression for selected features from its plot configuration.
`validate` and standalone `plot` require the `hdf5-io` Cargo feature.
The `plot` command also requires `plots`.

Run `cargo test --locked --test expression_cli` for a small count-fixture
workflow, including fresh and resumed PCA, metadata alignment, standalone
annotation, and H5AD readback.
