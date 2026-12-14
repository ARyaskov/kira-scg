# Cell metadata

External tables are UTF-8 CSV or TSV files with a header containing `barcode`.
Rows may be in any order. Barcode matching is exact and case-sensitive. Empty
or duplicate barcodes are errors. Strict matching requires the same barcodes
on both sides. Permissive matching reports missing and unmatched barcodes and
fills cells without a matching row with missing values.

Columns are categorical unless declared numeric. For example:

```bash
kira-scg qc --input filtered_10x/ --metadata cells.tsv \
  --metadata-numeric age,score --export-h5ad filtered.h5ad --out qc.json
```

With `--metadata-permissive`, the QC JSON report includes matching details.
Empty fields are missing. The string `NA` is an ordinary category. Numeric
values must be finite and are stored as double-precision numbers with NaN for
missing values. Categorical values use an integer code per cell and a
dictionary sorted by label. Data imported with an existing category dictionary
retains its dictionary order.

Grouping accepts one or more categorical columns, for example
`cell_type,sample_id`. Group order follows the tuple of category codes.
Cells missing any grouping key are excluded and remain aligned to the cell
axis. Groups report their size and can be checked against a minimum cell count.

Filtering subsets every metadata column in cell order. H5AD export preserves
categorical dictionaries and missing codes. Duplicate column names are
rejected on import. The CLI replaces conflicting
annotations with its computed values by default. Use
`--metadata-conflicts rename` to preserve them under unique `input_` names
or `--metadata-conflicts error` for strict validation. The library function
`export_h5ad` defaults to strict validation.

H5AD integer, unsigned integer and boolean annotations retain their types
and nullable masks. Strings are dictionary encoded. Use
`--categorical sample_id,batch` to treat integral or boolean values as
category labels for grouping. Missing values stay missing. Floating-point
labels must be integral with magnitude below 2^53.
