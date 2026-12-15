# Composable geometry commands

These commands operate on numerical coordinates, ranked neighbor tables and
sparse graphs. Each command writes an atomic output file and preserves the
input cell order. Place outputs in separate files from the inputs.

## Coordinates and neighbors

The input is a tab-separated file with a header. Its first column must be
`id` or `barcode`, followed by one or more numerical columns. You can use
the `pca/embeddings.tsv` written by `analyze` directly. Coordinate indices
are one-based and count only numerical columns. Selected coordinates must be
finite. Row IDs must be unique and nonempty.

```bash
kira-scg neighbors --input results/pca/embeddings.tsv --out knn.json \
  --dims 1:10 --neighbors 20 --metric euclidean --neighbor-method exact
```

This requests exact nearest neighbors without self-neighbors. Use
`--include-self`, `--l2-normalize`, or another metric when needed.
Approximate search can save an HNSW index with `--index-out cell-index.bin`.
Use `--index-in cell-index.bin` with the original coordinate file,
dimension selection, metric, normalization, seed, and construction settings
to reuse it. Exact mode has no approximate index to persist.

Ranked neighbor JSON stores a format tag, version, IDs, neighborhood
size, selected algorithm, metric, flattened indices, and flattened
distances. Each index refers to a zero-based position in the ID list.
Indices and distances are row-major and matched by position.

## Graphs and clustering

```bash
kira-scg graph --input knn.json --out snn.json --kind snn --prune 0.06666666666666667
kira-scg cluster --input snn.json --out clusters.tsv \
  --method leiden --resolution 0.5,1 --seed 42 --diagnostics clustering.json
```

SNN computes Jaccard similarity over the ranked neighborhoods. The
`knn` graph kind supports `--symmetry directed`, `union`, or `mutual`.
Its default weights are one. Distance weights are available for graph
interchange. Clustering requires symmetric similarity weights. A
single-resolution run writes a `barcode` and `cluster` column. Several
resolutions produce separate membership columns. The optional `--initial`
file must be a two-column membership TSV with the same ordered IDs.

Sparse graph JSON stores the cell IDs, an explicit graph kind, a format
version, CSR offsets, zero-based indices and weights. Rows are sorted by
column index. The pruned edge count is populated for SNN.

## Embeddings

Build UMAP from coordinates, ranked neighbors, or a fuzzy graph.
The UMAP neighborhood size includes the observation itself. A precomputed
search without self-neighbors must provide at least one fewer neighbor
per row than the requested UMAP size.

```bash
kira-scg umap --input results/pca/embeddings.tsv --out umap-direct.tsv \
  --dims 1:10 --neighbors 30 --metric cosine --min-dist 0.3 --init spectral
kira-scg neighbors --input results/pca/embeddings.tsv --out knn-umap.json \
  --dims 1:10 --neighbors 29 --metric cosine
kira-scg graph --input knn-umap.json --out fuzzy.json --kind fuzzy --neighbors 30
kira-scg umap --input fuzzy.json --source fuzzy --out umap.tsv \
  --neighbors 30 --min-dist 0.3 --init spectral
```

With `--source neighbors`, UMAP constructs the fuzzy graph directly from a
ranked neighbor JSON file. Fuzzy UMAP graphs have a distinct kind tag.
The UMAP optimizer rejects clustering SNNs passed as precomputed fuzzy graphs.

```bash
kira-scg tsne --input results/pca/embeddings.tsv --out tsne.tsv \
  --dims 1:30 --method barnes-hut --perplexity 30 --seed 42
```

The exact t-SNE method is intended for small problems and enforces a
quadratic workspace budget. Barnes-Hut is available for two output
dimensions. Its affinity search can use the approximate neighbor backend.
Use `--source neighbors --method barnes-hut` to load ranked squared
Euclidean distances from a previous neighbor search. In this mode
the default initialization is random.
Embedding outputs begin with an ID column and put each axis in its own
column. UMAP defaults to spectral initialization. t-SNE defaults to using
the leading selected coordinates, which should be PCA scores. Use
`--init random` or an aligned TSV with `--init-coordinates` to override
initialization.

Use `--memory-mib` to adjust the input checks and computational workspace
budgets. The JSON reader parses directly from a buffered file and limits
serialized byte length. The TSV reader retains selected numeric columns
and identifiers. The computational kernels apply their stage-specific
workspace checks. These are component budgets and do not impose an
operating-system RSS limit. JSON is intended for composability and
inspection. It can be larger and slower to parse than an output intended
for high-throughput binary transport.

## Verification

Run `cargo test --locked --test geometry_cli` to exercise the public command
chain, including stable cell order, coordinate selection, ranked distances,
sparse graph interchange, deterministic UMAP, t-SNE finite output, and
failure behavior on malformed arrays.
