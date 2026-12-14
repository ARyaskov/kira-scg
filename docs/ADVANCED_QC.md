# Sample-aware quality control

Fixed thresholds apply to RNA expression before feature filtering. The
mitochondrial limit uses a fraction. The count bounds and maximum number of
detected genes can be supplied separately.

```bash
kira-scg qc --input counts.h5ad --layer counts --out qc.json \
  --qc-by sample_id --mad-threshold 3 --min-counts 500 --max-genes 7000 \
  --ribo-genes ribosomal.txt --qc-gene-set stress=stress.txt \
  --cell-qc-tsv cells.tsv --export-h5ad filtered.h5ad
```

`--qc-by` groups by one categorical observation column. With
`--mad-threshold`, the program estimates a lower cutoff for positive
library totals and detected genes on their `log1p` scales and an upper
cutoff for the mitochondrial fraction on its original scale. Each cutoff
is the median plus or minus the requested multiple of the MAD scaled by
1.4826. A metric needs at least three finite observations in its eligible
domain and a nonzero MAD. Without `--qc-by`, adaptive thresholds pool cells.
Cells missing the chosen grouping category receive their own report row and
are subject to the fixed criteria. They have no adaptive cutoff. Exact
equality at a cutoff passes the corresponding criterion.

Input cells with zero total expression have an undefined mitochondrial
fraction. They are dropped by default. With `--zero-library keep`, they
are eligible when they pass the other cell filters. Gene filtering can
leave a retained cell with no counts. The final metrics report these cells
and their mitochondrial fractions remain undefined.

`--ribo-genes` and repeated `--qc-gene-set NAME=PATH` options accept one
feature ID or symbol per line. They ignore blank lines and comments starting
with `#`. If one feature matches both its ID and its symbol, that feature
is counted once. Gene sets report the matching features and expression
fractions. They do not apply additional filters.

The summary reports input metrics, metrics for selected cells on the original
matrix, and final metrics after feature filtering, grouped by sample when
requested. The TSV contains the input cells in barcode order and includes
advanced filter reasons and gene-set counts and percentages when available.
Reason counts can overlap when a cell fails multiple criteria. The H5AD
`pct_counts_mt` field uses percentages, and an undefined fraction is NaN.
