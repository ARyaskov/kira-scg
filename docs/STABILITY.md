# Clustering under changes in cell filtering

Use `kira-scg analyze --input INPUT --out OUTPUT --stable-clustering` or
set `"stable_clustering": true` in the analysis configuration. The default
continues to maximize the graph objective. Use that default when reproducing
a conventional single-graph analysis.

## Selection rule

For each requested resolution, start with the cells and genes retained by
the configured filters. Construct up to three subsets of cells. For library
size and detected gene count, trim both tails separately for each metric.
For mitochondrial fraction, trim only the upper tail. Each tail removes at
most floor(n / 20) cells. All cells tied at the boundary stay together.
Skip nonfinite metrics, duplicate or unchanged subsets and subsets that
cannot support the requested neighborhood or PC indices.

Each subset keeps the original filtered gene axis. The minimum cells per
gene filter runs only during initial QC. Each subset starts from its own
sparse count columns and aligned regression covariates. Refit normalization,
variable feature selection, scaling, PCA, neighbors, SNN and clustering
with the configured settings. Explicit feature lists remain fixed. Each
subset uses the standard graph objective to select its partition.

Score each original full-graph start by its mean adjusted Rand index (ARI)
against the subset partitions on their shared cells. Choose the highest
mean, breaking ties with the usual graph selection rule. The output keeps
all retained cells, their order and the full graph. Neither reference labels
nor Seurat results enter selection. With fewer than 20 cells, one start or
no usable subset, use the original objective. See `selected_start` (zero
based) and `mean_agreement` (one score per start, absent on fallback) in
`clustering/summary.json`.

Allow up to three additional fits per resolution. The memory budget applies
to individual workspaces. Full analysis results also remain resident.
Subsets can underrepresent rare populations concentrated in a QC tail.
ARI favors agreement on large groups and does not establish biological
correctness. Selection can reduce modularity or agreement with Seurat.

## Validation

The [cohort protocol](COHORT_VALIDATION.md) uses all 2,700 PBMC3k cells
and a deterministic sample of 2,000 cells each from PBMC10k and PBMC68k.
Initial QC requires at least 200 detected genes per cell and three cells
per gene. Moderate QC adds more than 200 and fewer than 5,000 genes and
less than 10% mitochondrial counts. Tutorial QC instead adds more than
200 and fewer than 2,500 genes and less than 5% mitochondrial counts.
All runs use PCs 1 through 10 and resolution 0.5. The scoring script checks
cell IDs, counts, detected genes and mitochondrial fractions against Seurat
6.0.1 and verifies identical full-graph start diagnostics in both Rust runs.

### Stability across filters

Each entry compares two filtrations **within one method** on the common
barcodes. Before uses revision `66626d3`. Stable uses the option above.

| Input | Filter pair | Before | Stable | Seurat |
|---|---|---:|---:|---:|
| PBMC3k | Initial / moderate | 0.897129 | 0.936448 | 0.770164 |
| PBMC3k | Initial / tutorial | 0.811808 | 0.828910 | 0.827185 |
| PBMC3k | Moderate / tutorial | 0.868104 | 0.815772 | 0.799796 |
| PBMC10k sample | Initial / moderate | 0.807313 | 0.851828 | 0.806259 |
| PBMC10k sample | Either / tutorial | n/a | n/a | n/a |
| PBMC68k sample | Initial / moderate | 1.000000 | 1.000000 | 1.000000 |
| PBMC68k sample | Either / tutorial | 0.943783 | 0.943730 | 0.947102 |

The lowest evaluable ARI increased on PBMC3k and the PBMC10k sample.
PBMC3k lost agreement between moderate and tutorial QC. Initial and
moderate QC retained the same cells in the PBMC68k sample. The tutorial
cutoffs left only one cluster in the PBMC10k sample, so ARI is omitted
where it would be uninformative.

### Agreement with Seurat at the same filter

| Input | Filter | Cells | Before | Stable |
|---|---|---:|---:|---:|
| PBMC3k | Initial | 2700 | 0.786785 | 0.806955 |
| PBMC3k | Moderate | 2694 | 0.903942 | 0.848868 |
| PBMC3k | Tutorial | 2638 | 0.980116 | 0.930041 |
| PBMC10k sample | Initial | 1959 | 0.997468 | 0.928510 |
| PBMC10k sample | Moderate | 1248 | 0.999050 | 0.999050 |
| PBMC10k sample | Tutorial | 34 | n/a | n/a |
| PBMC68k sample | Initial or moderate | 2000 | 0.991783 | 0.991783 |
| PBMC68k sample | Tutorial | 1985 | 0.992918 | 0.989640 |

These exploratory results cover overlapping cells and a single clustering
configuration. They do not imply uniform improvement across filters,
random seeds, tissue types or full cohorts.

## Reproduction

Prepare inputs and environments as in the cohort protocol. Set `BEFORE`
to the saved release executable from `66626d3` and `AFTER` to the current
release executable. Use an empty output directory for a new run.

```bash
DATA=target/cohort-inputs
MEX=target/pbmc3k/filtered_gene_bc_matrices/hg19
OUT=target/robust-validation
for name in pbmc3k pbmc10k pbmc68k; do
  input="$DATA/$name"
  if [ "$name" = pbmc3k ]; then input="$MEX"; fi
  for suffix in -initial -moderate ''; do
    Rscript --vanilla tests/cohort_seurat.R "$name$suffix" "$input" "$OUT/$name$suffix-r"
  done
done
python3 tests/stability_validation.py --before "$BEFORE" --after "$AFTER" \
  --mex "$MEX" --data "$DATA" --out "$OUT"
```

The script writes `stability.json`. Add `--score-only` to rescore existing
outputs without running either binary.
