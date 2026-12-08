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
rejected on import. H5AD export rejects imported columns named `_index`,
`n_counts`, `n_genes`, `pct_mt`, `total_counts`, `n_genes_by_counts`, or
`pct_counts_mt` to preserve the meaning of generated QC annotations.
