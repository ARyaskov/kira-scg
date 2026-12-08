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
axes. H5AD export writes cell annotations and the standard gene annotations.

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
`unknown` when appropriate. Raw integer declarations require integer-encoded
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
