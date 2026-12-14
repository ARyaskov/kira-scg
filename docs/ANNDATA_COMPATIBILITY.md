# AnnData H5AD input

The optional `hdf5-io` feature reads AnnData `.h5ad` alongside the existing
Cell Ranger HDF5 and 10x MEX inputs.

```bash
kira-scg load --input dataset.h5ad --layer X --out summary.json
kira-scg load --input dataset.h5ad --layer layers/logged \
  --expression-scale log1p --log-base 2 --out summary.json
kira-scg qc --input dataset.h5ad --layer counts --out qc.json
```

| Layer argument | Matrix | Feature annotations |
| --- | --- | --- |
| `X` (default) | `X` | `var` |
| `counts` | `layers/counts` | `var` |
| `layers/<name>` | The named layer | `var` |
| `raw` | `raw/X` | `raw/var` |

All matrices use `obs` for the cell axis. Observations and feature identifiers
must be unique and nonempty. The reader supports AnnData root and CSR/CSC
encodings at version 0.1.0, and dense arrays, cell and feature dataframes, and
categorical encodings at version 0.2.0. String, categorical, numeric,
boolean, and supported nullable annotations are available through the library
axes. QC exports aligned annotations on both axes.

AnnData stores cells by genes. Its CSR buffers already form the CSC buffers of
the transposed matrix. AnnData CSC is transposed in linear time. Dense inputs
are converted to sparse storage in row blocks of up to 262,144 values, with a
minimum block of one row. Each selected layer uses its own sparsity pattern.

Explicitly selecting the conventional `layers/counts` path declares counts
unless an expression scale overrides it. The HDF5 data type determines whether
those counts are exact integers or real-valued. KIRA exports include the scale
of `X` in `uns/kira_scg/expression_scale`. Other matrices default to unknown
even when they contain exact integers. Set `--expression-scale` to
`raw-integer`, `raw-real`, `library-size`, `log1p`, `transformed`, or
`unknown` when appropriate. By default, raw integer declarations require integer-encoded
values. Exact integer expression without count provenance stays available to
the library as expression. Count QC and normalization require a raw count
scale.

Floating-point inputs use `f32` storage precision. Negative, nonfinite,
overflowing, and nonzero values below that range are rejected. Signed transformed expression that contains
negative values is unsupported. HDF5 expression types outside integers and
floats are unsupported. Newer AnnData dataframe layouts require conversion
to a supported encoding before import.

See the [AnnData on-disk format](https://anndata.scverse.org/en/stable/fileformat-prose.html)
and [expression scale conventions](EXPRESSION_SCALES.md).

## Feature identity and export

The ID defaults to `gene_ids`, then `gene_id`, then the index. The symbol
defaults to `gene_name`, `gene_symbols`, `gene_symbol`, `feature_name`, then
the index. Override these choices with `--gene-id-column` and
`--gene-symbol-column`. ID uniqueness is required within a feature type.
QC writes stable IDs as the index and saves a displaced index in
`kira_original_index`. On re-import, a marked QC index takes precedence
over other ID columns. A valid `mt` flag overrides the mitochondrial prefix
heuristic per feature. An explicit gene list overrides both.

QC rebuilds the output from the selected matrix. Use
`--keep-layer spliced,unspliced` to include additional layers aligned by
cell and feature ID in the same order. Each requested layer uses additional
memory. Generated counts take precedence and duplicate layer names fail.
Source raw, embeddings, graphs and unstructured annotations are omitted.
See [annotation conflicts](METADATA.md) and [count conversion](EXPRESSION_SCALES.md).
