# Hierarchical signature scoring

Use the same signature table and evidence configuration with the integrated
analysis or with a previously computed partition.

```bash
kira-scg annotate --input results/analysis.h5ad --cluster-key louvain \
  --signatures signatures/human_pbmc.tsv --out annotations
```

Rows contain a label, feature ID or unique gene symbol, signed weight,
minimum positive marker count and optional parent, species and source.
A feature must resolve at most once per label. Missing markers stay in the
weight denominator. Negative markers reduce scores and never count toward
the required positive support. The effect of a shared marker depends on
its enrichment, detection fraction and expression relative to its highest
group mean. Scores consequently depend on the partition being annotated.

Each label may have a single parent. Parents with signatures must independently
pass the support and score criteria. Parents without signatures group
descendants but cannot be emitted as inferred types. Cycles are errors.
At each level, compare the strongest supported candidate in each branch.
Stop if the margin over the next branch is at or below the configured
minimum. Retain the deepest resolved signed ancestor with status `parent`,
or abstain if none exists. When the only eligible candidate has no competitor,
compare against zero. Set `evidence.hierarchical` to false for flat ranking
without peak scaling. The output reports the candidate lineage, the smallest
successful branch margin, and the competing branch score at that decision.
Manual overrides are marked explicitly and receive no model confidence.

## Calibrating a frozen panel

The raw score is an evidence index. To estimate reliability, collect margins
and correctness from independently labeled groups held out by donor with
the same marker panel, thresholds and preprocessing. Include a representative
range of margins and enough groups to estimate error at the intended cutoff.
Never include evaluation labels. Supply these observations under `evidence`
in the JSON config. The following illustrates the format only.

```json
{"evidence":{"calibration":[{"margin":0.02,"correct":false},
                            {"margin":0.08,"correct":true}],
             "min_confidence":0.8}}
```

The estimator pools tied margins and uses adjacent-violator isotonic
regression to estimate a monotone empirical fraction correct. Between observed
margins it uses the next block, and at the extremes it extends the nearest
block. Confidence remains null without examples. An enabled threshold needs
calibration data and returns `low_confidence` below the cutoff. Inspect
`annotations.json` for the confidence and the supporting, conflicting and
missing markers. The estimate is panel- and population-dependent.
