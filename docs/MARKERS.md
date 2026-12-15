# Marker discovery

Use `markers` to compare cell-level expression across metadata groups:

```bash
kira-scg markers --input cells.h5ad --layer X --expression-scale log1p \
  --group-by cell_type --method wilcoxon --contrast one-vs-rest \
  --min-pct 0.1 --min-log2fc 0.25 --adjust-method bh --top 100 --out markers/
kira-scg markers --input filtered_10x/ --metadata cells.tsv \
  --group-by condition --group treated --reference control --method welch \
  --normalize --scale-factor 10000 --out markers/
```

Without a group selector, one-vs-rest runs for every assigned group.
A group and a reference select a pairwise comparison. For multiple grouping
columns, pass a JSON array of labels to `--group` or `--reference` in the
same order as `--group-by`. Rows with missing grouping keys are excluded.

H5AD input uses the selected layer's provenance or a declared scale.
`--feature-type` selects the assay before normalization, testing, and
p-value correction. It defaults to `Gene Expression`.
`--normalize` explicitly applies library-size normalization and natural
log1p to raw counts. Unknown expression is rejected. For a declared
other transformed scale, use `--fold-change none` to omit fold changes.
See [statistics](STATISTICS.md) for formula and test details.

Wilcoxon `--pvalue-method auto` selects an exact, permutation, or asymptotic
test based on group sizes and the tied ranks. Use `--pvalue-method asymptotic`
for comparison with the asymptotic Scanpy or Seurat result, and match their
tie and continuity settings. `--permutations` controls the number of Monte
Carlo draws, and `--seed` controls the reproducible random sequence.
`--index-memory-mb` caps Wilcoxon gene-index entry storage in MiB
(default 1024). The command scans consecutive gene blocks when needed.

Each contrast corrects all defined p-values across its genes independently.
The default correction is Benjamini-Hochberg. Bonferroni and unadjusted
p-values are available. Undefined p-values are omitted from the testing
family and stay blank. Detection, effect, direction, and top-N selection
operate after the testing family is defined, so they cannot change any
adjusted p-value. Detection filtering uses the larger fraction of the two
groups. The effect threshold uses the absolute log2 fold change.

Default ranking is by adjusted p-value, then unadjusted p-value, then source
gene order. Ranking options include p-value, test statistic, log2 fold
change, and Wilcoxon AUROC. For signed ranking metrics, `both` orders by
magnitude and `positive` or `negative` orders by the selected direction.
AUROC uses the distance from 0.5 for both directions. Without fold change,
direction is determined by the mean difference.

`markers.tsv` includes gene identifiers, contrast, group sizes, means,
detection fractions, fold change when available, test statistics, p-values,
ranks, and statuses. The `pvalue_method` column records the Wilcoxon method
used for each defined test. `neg_log10_p` and `neg_log10_p_adjusted` retain
tail resolution when the ordinary probabilities round to zero.
`summary.json` records tested gene and selected marker
counts and metadata matching. `pipeline_step.json` records the inputs, scale,
normalization, configuration, and testing family. Each file is written
atomically.

Cell-level marker discovery is exploratory. Condition-level inference
requires independent biological replicates, typically modeled as samples after
pseudobulk aggregation.

## Pooled comparisons

Repeat a selector to form a union on either side of the comparison.

```bash
kira-scg markers --input results/analysis.h5ad --group-by louvain \
  --group 5 --reference 0 --reference 3 --fold-change seurat \
  --adjust-method bonferroni --out pooled
```

With explicit references, cells outside the two pools are excluded. When
only groups are supplied, their complement includes every other assigned
cell. Missing keys remain excluded. The minimum size applies after pooling.
Unknown, overlapping or repeated groups are errors. Each selector is a
single literal label or, for multiple metadata columns, a JSON array such
as `--group '["donor1","A"]' --group '["donor2","A"]'`. Labels containing
commas are not split. Pooled output labels encode lists of tuples. The
provenance records the original selectors. Each selected cell contributes
once to the contrast, with the same statistical options as a single group.
