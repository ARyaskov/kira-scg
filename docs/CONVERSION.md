# Import AnnData Zarr, MuData, and Loom

The optional Python adapter converts one expression matrix to H5AD for the
existing Rust CLI. It uses the Python interoperability environment in
[tests/requirements-interop.txt](../tests/requirements-interop.txt). AnnData
already brings h5py, pandas, and Zarr into that environment.

```bash
python3 scripts/convert_scg.py --input atlas.zarr --out rna.h5ad \
  --layer layers/counts --counts
python3 scripts/convert_scg.py --input multimodal.h5mu --modality rna \
  --include-global-obs --out rna.h5ad --layer layers/counts --counts
python3 scripts/convert_scg.py --input legacy.loom --out rna.h5ad \
  --cell-id CellID --feature-id Accession --layer layers/counts --counts
kira-scg qc --input rna.h5ad --out qc.json
```

The destination receives the selected matrix as `X`. Use `--counts` only
when the source matrix's provenance establishes that it contains counts.
Integer input remains exact. Floating-point counts keep their original type
and are marked as raw real counts. A selected matrix is unclassified in
kira-scg unless the caller declares the scale or the source `X` includes
kira-scg expression-scale metadata. Scanpy's `uns/log1p` metadata is
also copied when selecting `X` without overriding its scale.

AnnData Zarr input supports dense, CSR, and CSC matrices with matching
`obs` and `var` dataframes. Use `--layer raw` to combine the source
`raw/X` and `raw/var` with the main `obs`. For MuData, choose a modality
explicitly. The adapter preserves its local annotations and axis order.
`--include-global-obs` adds columns missing from modality `obs` after
alignment through `obsmap`. It rejects an inconsistent map or cell identity.
When a global and a local column have the same name, the local column wins.
If a MuData modality has no feature type annotations, the adapter uses
`Gene Expression` for the modality named `rna` and the modality name for
other matrices. Use `--feature-type` to identify an otherwise unannotated
matrix with a standard feature type.

Loom uses features as rows and cells as columns. Import transposes the main
matrix or selected layer into cells by features and carries the corresponding
one-dimensional attributes with each axis. The default identity attributes
are `CellID` and `Accession`, and both names can be overridden. The common
`Gene` attribute also supplies the gene symbol when `gene_name` is absent.
Other Loom attributes that cannot become ordinary one-dimensional H5AD
columns are listed in `uns/kira_scg_conversion`.

The adapter copies sparse buffers and dense tiles in bounded slices
(configurable with `--block-bytes`, default 8 MiB). Storage backends may
decompress a whole source chunk and hold their own caches. Axis annotations
remain in memory. Sparse matrices stay in their source storage orientation
and numeric precision. Loom is dense on disk and produces a dense H5AD.
The converter validates dimensions, sparse bounds, finite nonnegative
expression, and unique axis IDs. The downstream Rust reader applies its own
precision and matrix canonicalization rules.

The output contains the selected expression matrix and its axis annotations.
Other expression layers, embeddings, graphs, and most unstructured metadata
are outside this conversion. The destination directory must already exist.
A completed output is published without overwriting an existing file.

```bash
python3 tests/convert_interop.py target/release/kira-scg
```
