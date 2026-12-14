# Pseudobulk

Aggregate raw integer counts within groups defined by cell metadata:

```bash
kira-scg pseudobulk --input cells.h5ad --layer counts \
  --group-by cell_type,sample_id --min-cells 10 \
  --aggregation sum --format both --export-h5ad --out pseudobulk/
```

Use `--metadata cells.tsv` to join external annotations to 10x or H5AD input.
The raw active matrix must have exact integer provenance. Counts are summed
with checked 64-bit unsigned arithmetic per gene and sample. Aggregation
rejects transformed expression, real counts, and any count or library total
that overflows. Known H5AD floating-point counts can opt into
[checked conversion](EXPRESSION_SCALES.md). No normalization is applied.
The default feature type is `Gene Expression`.

The default biological sample field is `sample_id`. Use `--sample-column`
for another categorical field. Each resulting group must contain only one
sample unless `--allow-mixed-samples` explicitly permits pooling. A pooled
group lists every source sample. The default donor and condition fields are
`donor_id` and `condition` when present. Use `--donor-column` and
`--condition-column` to specify alternatives. When a field is present, all
retained cells in each group must have the same nonmissing value, even when
sample pooling is permitted. Groups smaller than `--min-cells` and cells
missing any grouping key are excluded and counted in the summary.

A biological sample must have a consistent donor and condition across
all retained groups. For repeated local IDs, use a composite key such as
`--sample-key donor_id,visit` and include the corresponding columns in
`--group-by`. A composite key changes identity checks. Group boundaries still follow
`--group-by`. Use `--categorical` to convert integer identifiers.

Rows of `design.tsv` follow matrix column order. The table records IDs,
condition, batch, pooling, library size, cell count and the grouping columns.
Use `--batch-column` to override `batch`. Groups with incomplete or mixed
batch labels receive a blank batch and an explicit flag. H5AD obs exposes
the individual grouping columns alongside canonical sample annotations.
The replicate summary counts distinct donors, falling back to samples when
donor annotations are absent. It stratifies by condition and by the literal
group key `cell_type` when present. Pooled observations do not contribute
independent units. Fewer than two units or any pooling triggers a warning.

The Matrix Market file, `counts.mtx`, and optional dense `counts.tsv` use
genes as rows and samples as columns. TSV rows are streamed. H5AD export
writes the transposed sample-by-gene matrix as CSR with exact unsigned
integers. `samples.tsv` and `genes.tsv` identify each matrix axis in order.
`summary.json` records cell counts, library sizes, source samples and
exclusions, and `pipeline_step.json` records input provenance and settings.
Matrix Market and TSV use decimal integers. Downstream readers with signed
64-bit or double-precision limits can represent a smaller integer range than
these files.

The kernel scans each retained cell's CSC entries once. It uses direct
integer indexing when the full accumulator costs at most 4 MiB and there
are at least as many stored input entries as possible aggregate pairs.
Otherwise, it uses a sparse count map per group. Sample, donor, and condition
consistency checks compare dictionary codes, and library totals are checked
over the aggregated counts. Group and gene order are deterministic.

This historical kernel comparison used kira-scio 0.1.0. See
[current benchmarks](BENCHMARKS.md) for measurements on kira-scio 0.3.0.

On the synthetic million-cell fixture with 2,000 genes, 8 million input
entries, and 128 cell-type/sample groups, sparse-only accumulation took 1.66 s
end to end and adaptive accumulation took 1.35 s. Peak RSS was 397,020 and
396,840 KiB. The optimized aggregation phase took 21 ms, and both commands
produced byte-identical Matrix Market files. These are single timed runs of
release binaries on the host described in [PCA optimization](PCA_OPTIMIZATION.md).

Pseudobulk produces samples for tools such as DESeq2, edgeR, and limma-voom.
Condition-level inference still requires an appropriate design with
independent biological replicates and sufficient samples per condition.
