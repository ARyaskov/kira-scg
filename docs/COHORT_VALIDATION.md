# Seurat comparison across cohorts

This validation exercises the public CLI on independent inputs. The R reference
uses Seurat 6.0.1, SeuratObject 5.4.0, sctransform 0.4.3 and R 4.6.2. Native
release builds used Rust 1.100.1 on Apple Silicon. The pipeline uses no truth
labels to fit expression, select features or cluster cells. The prior
[matched-settings report](SEURAT_VALIDATION.md) uses a different neighbor
search and clustering seed. Its ARI of 0.987704 is a separate result.

## Clustering

Both pipelines start from the same matrices. Initial filtering requires 200
detected genes per cell and three cells per gene. The
[PBMC3k tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial)
then retains cells with more than 200 and fewer than 2,500 genes and less
than 5% mitochondrial counts. The second block omits just these extra
filters on all three cohorts. This sensitivity check was added after the
tutorial cutoffs left a single cluster on the PBMC10k sample.

| Filters | Input | Cells retained | HVGs shared / 2,000 | Groups Rust / R | ARI | NMI | Matched cells |
|---|---|---:|---:|---:|---:|---:|---:|
| Tutorial | PBMC3k | 2,638 | 2,000 | 9 / 9 | 0.980116 | 0.973647 | 2,612 |
| Tutorial | PBMC10k sample | 34 | 1,998 | 1 / 1 | n/a | n/a | 34 |
| Tutorial | PBMC68k sample | 1,985 | 1,999 | 8 / 8 | 0.992918 | 0.986680 | 1,976 |
| Initial | PBMC3k | 2,700 | 2,000 | 10 / 9 | 0.786785 | 0.870295 | 2,411 |
| Initial | PBMC10k sample | 1,959 | 1,999 | 11 / 11 | 0.997468 | 0.997207 | 1,957 |
| Initial | PBMC68k sample | 2,000 | 1,999 | 8 / 9 | 0.991783 | 0.986345 | 1,988 |

PBMC3k uses all 2,700 input cells. Each larger cohort uses 2,000 cells
before filtering, selected by lowest SHA-256 of the barcode, then restored
to source order. The original matrices contained 11,769 and 68,579 cells.
Sampling limits memory and runtime. It also changes detection rates and
the graph, so these are neither full-cohort estimates nor scaling tests.
In the PBMC10k sample, 1,916 of the 1,959 initially retained cells had at
least 5% mitochondrial counts. A single group cannot test partition agreement.
Seurat reported LOESS conditioning warnings on the 34-cell subset.

Across the six runs, barcode and feature sets, library sizes and detected-gene
counts agree exactly. The largest absolute mitochondrial fraction error is
5.30e-8. Both methods use log normalization at 10,000, VST, scaled expression,
50 PCs, the first ten PCs for 20 neighbors and Louvain resolution 0.5. The
default reference uses Annoy and clustering seed 0. Rust uses exact neighbor
search and seed 42. Cluster numbers carry no meaning across runs. ARI and
NMI compare partitions directly. Matched counts maximize one-to-one overlap.

### Why the initial-only PBMC3k ARI falls below 0.90

One extra Rust group contains 113 cells from Seurat cluster 0 and 34 from
cluster 4. Another 82 cells from cluster 0 fall into the group matched to
cluster 2, and 51 go in the opposite direction. The genes and retained cells
are identical. These controls keep the same 2,700 cells and features, change
the R neighbor search and clustering seed, and compare two Rust PCA methods.

| Seurat search and seed | ARI vs default Rust PCA | ARI vs exact Rust SVD |
|---|---:|---:|
| Annoy, 0 | 0.786785 | 0.865597 |
| Annoy, 42 | 0.792015 | 0.870805 |
| Exact RANN, 0 | 0.791530 | 0.872870 |
| Exact RANN, 42 | 0.900160 | 1.000000 |

Even the two Seurat partitions in the first and last rows agree at ARI
0.865597. The graph and optimizer are sensitive to the combination of PCA
approximation, neighbor search and traversal order. The last row is a
diagnostic control. We kept all production defaults and reported every row.

## Annotation, contrasts and figures

The unchanged human PBMC panel recovered eight of nine tutorial identities
after cluster matching, previously seven. CD8 T cells now resolve separately
from NK cells. Memory CD4 T cells lead their group by 0.00822, below the
0.02 margin, leaving the call Unknown. These are cluster-level comparisons
against manual tutorial labels. They do not measure per-cell truth. Isotonic
calibration has synthetic tests only. No independent calibration set for this
panel was supplied, so confidence is null.

For Seurat cluster 5 against the union of 0 and 3, native selectors compare
163 cells against 1,022. All 9,296 native rows matched the previous explicit
metadata grouping on every column except the two group names. Seurat returned
9,409 genes. Among 9,206 shared genes, Spearman correlation of log2 fold
changes was 0.998675. Different memberships and feature cutoffs affect this
comparison. Correlation does not establish equality of significance calls.

The run validates the output H5AD and renders a four-panel vector PDF with
UMAP clusters, MS4A1 expression, a detected-gene violin and a marker dot
plot. The visual check covers layout and legibility. UMAP orientation and
pixel-level agreement with ggplot2 are outside this comparison.

## Residual normalization

Raw UMI counts enter each fit before cell filtering. Both methods select
2,000 genes. Compare centered residuals per shared gene on aligned cells.
The Seurat reference uses SCTransform v2 with seed 42 and the native R
fallback because glmGamPoi was absent. The Rust [SCT model](SCT.md) uses
bounded likelihood updates and a median trend. Its separate ranking and
output clipping bounds follow the reference. The initial moment estimate
with one clipping bound shared just 377 genes on PBMC3k. The change uses
the same score equation, iteration count and clipping rules on both inputs.

| Input | Cells | Shared genes | Median Pearson r | Fifth percentile r | RMSE |
|---|---:|---:|---:|---:|---:|
| PBMC3k | 2,700 | 1,945 | 0.999901 | 0.997533 | 0.112004 |
| PBMC68k sample | 2,000 | 1,911 | 0.999989 | 0.999372 | 0.062809 |

The overlap on the second cohort is an independent check of the same
estimator. High correlation measures pattern agreement on the intersection.
It does not imply the same variance, gene ranking, corrected UMI counts or
downstream clusters. The binary used for this comparison predated
[corrected counts and model reuse](SCT.md). Both R fits
emitted warnings. PBMC3k had 216 iteration-limit, four alternation-limit
and 36 NaN warnings. PBMC68k had 58, two and 16 respectively. These
are warning counts, not numbers of affected genes. All exported residuals
were finite. Both R fits reproduced the same feature IDs and residual
bytes on replay. The reference script records warning frequencies in
`warnings.txt`. Reproducibility does not guarantee fit convergence.

## Cross-donor label transfer

The [Baron et al. pancreatic islet data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133)
supply author annotations independent of the marker panel. GSM2230757
provides 1,937 reference cells. GSM2230758 contributes all 1,724 query
cells. Query labels were withheld from both methods until scoring.

Rust computes one unsupervised PCA over both samples, then uses 20 PCs,
mutual nearest neighbors and [reference votes](INTEGRATION.md). Seurat
uses reference-only PCA with 20 dimensions for
[FindTransferAnchors](https://satijalab.org/seurat/reference/findtransferanchors)
and [TransferData](https://satijalab.org/seurat/reference/transferdata).
The GEO gene symbols did not match the native mitochondrial prefix.
No mitochondrial cutoff was applied to these donors.
Both workflows see query expression. The projection methods differ, so this
comparison measures complete workflows. It does not isolate the classifiers.

| Method | Calls | Correct | Wrong | Abstained | Coverage | Correct / all | Correct / calls | Macro F1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| kira-scg | 1,606 | 1,596 | 10 | 118 | 93.16% | 92.58% | 99.38% | 0.6904 |
| Seurat | 1,724 | 1,649 | 75 | 0 | 100% | 95.65% | 95.65% | 0.8127 |

Among the 1,606 cells that Rust labeled, Seurat classified 1,594 correctly.
Among the remaining 118, Seurat classified 55 correctly and 63 incorrectly.
This subset is selected by the Rust confidence policy. The all-cell
comparison avoids conditioning on one method's decisions.

Macro F1 averages the 14 observed types equally and counts abstentions as
missed calls. Rust recovered 210 of 301 ductal cells and none of the six
Schwann cells. Seurat recovered 241 and six respectively. Small classes
have high uncertainty. Reference coordinates remained fixed. Across all
cells, the fraction of 15 nearest neighbors from the other donor changed
from 5.51% to 13.64% after Rust correction, while same-type neighbors
changed from 98.00% to 97.95%. Mixing alone cannot establish that a
biological signal was preserved. There is only one held-out donor.

## Reproduce

From the checkout, follow [input and analysis](ANALYSIS.md#input-and-analysis)
through the PBMC3k checksum, extraction and assignment of `M`. Use a fresh
output directory. Python 3.13 ran with h5py 3.16.0, NumPy 2.5.5, pandas
2.3.3, SciPy 1.18.1 and scikit-learn 1.10.0. Use normal Python execution
with assertions enabled. Input SHA-256 pins in the preparation script
record the observed publisher downloads. The two 10x samples are 10k
PBMCs v3 and fresh 68k PBMCs donor A. The two GEO downloads contain
UMI counts and author labels.

```bash
set -eu
W=target/cohort-inputs
OUT=target/six-validation
mkdir -p "$W" "$OUT"
base=https://cf.10xgenomics.com/samples/cell-exp
curl -fLsS "$base/1.1.0/fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz" -o "$W/large.tar.gz"
curl -fLsS "$base/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5" -o "$W/ten.h5"
for s in 1 2; do
  id=$((2230756+s))
  curl -fLsS "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM$id/suppl/GSM${id}_human${s}_umifm_counts.csv.gz" -o "$W/human$s.gz"
done
python3 tests/validation_cohorts.py "$W"
for name in pbmc3k pbmc10k pbmc68k; do
  d="$W/$name"
  if [ "$name" = pbmc3k ]; then d="$M"; fi
  for suffix in '' -initial; do
    Rscript --vanilla tests/cohort_seurat.R "$name$suffix" "$d" "$OUT/$name$suffix-r"
  done
done
Rscript --vanilla tests/cohort_seurat.R transfer "$W/pancreas" "$OUT/transfer-r"
Rscript --vanilla tests/cohort_seurat.R sct "$M" "$OUT/sct-r"
Rscript --vanilla tests/cohort_seurat.R sct "$W/pbmc68k" "$OUT/sct68k-r"
python3 tests/cohort_compare.py --binary target/release/kira-scg \
  --mex "$M" --data "$W" --out "$OUT"
```

The resulting `comparison.json` includes contingency tables, label mapping,
PCA controls, marker statistics, residual correlations, transfer confusion
tables and abstention reasons. Run the same Python comparison with
`--stages score` to rescore existing outputs. A failed axis, count, feature
or finite-value check stops scoring. The script reports observed agreement
without selecting settings by ARI. It never supplies the reference partition
to the native clustering code. Exact SVD uses a 2 GiB workspace limit.

A second complete CLI run reproduced the comparison JSON and publication
PDF byte for byte against the saved references. Negative controls with an
altered UMI count, altered detected-gene count, substituted barcode and
empty reference each failed scoring.
