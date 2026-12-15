# Reference-based batch integration

`kira-scg integrate` aligns each query batch independently to a fixed reference
batch. It returns joint corrected coordinates and transfers known reference
labels to supported query cells.

```bash
kira-scg integrate \
  --input joint-coordinates.tsv \
  --metadata cell-labels.tsv \
  --reference-batch reference \
  --out-dir integrated
kira-scg neighbors --input integrated/geometry.tsv --out integrated/neighbors.json
```

## Prepare the shared coordinate space

The input TSV starts with `batch_id` and `cell_id`, followed by one or more unique
numeric coordinate columns. Use one jointly fitted PCA, one PCA basis onto which
all samples were projected with the same centering and scaling, or one compact
set of shared normalized features. Align source features by stable feature ID
before normalizing and projecting. Use the same feature order and compatible
normalization for every sample. Independently fitted PCA scores, UMAP coordinates
and batch-specific feature subsets may represent different axes and do not
support the distance calculation. The command can validate the table structure
and numeric values. It relies on the caller for the coordinate provenance.

For a joint PCA performed in kira-scg, retain a mapping from the unique cell IDs
used in the combined matrix to the source batch and barcode. Join that mapping
to the PCA output by ID and form the `batch_id`, `cell_id`, `PC1`, `PC2`, … table.
A batch can represent a library or sample. The same barcode can occur in
several batches. Each `(batch_id, cell_id)` must be unique within a table.

The metadata TSV has the exact header `batch_id`, `cell_id`, `label`. Include
reference annotations here. Missing reference rows and empty labels produce
unlabeled reference cells that can participate in geometric correction.
Optional query rows are validated by cell key and their labels are ignored
during fitting and transfer. This permits evaluation against separately
retained query labels without incorporating them in training. The input must
contain a labeled reference cell and at least one query batch.

## Correction and transfer

The correction finds exact Euclidean mutual nearest neighbors independently
for each query batch. The anchor rank is `--anchor-k` (default 10). Each query
anchor uses its nearest reciprocal match. A robust distance cutoff based on the
median and median absolute deviation drops unusually long matches. Within
locally supported neighborhoods of the retained anchors, a Gaussian-weighted
coordinate-wise median combines reference-minus-query displacements. Query
cells beyond anchor support retain their original coordinates. Reference
coordinates stay fixed.

For each supported query cell, up to `--transfer-k` labeled reference neighbors
(default 15) vote by inverse distance. If there are coincident reference
neighbors, only the selected coincident neighbors vote. Leave-one-out reference
predictions estimate class-specific precision in vote-share bands. The
confidence is the smaller of the query vote share and the add-one-smoothed
precision among reference predictions for that class in the same or higher
vote band. The query also has to fall within twice the 95th percentile of
leave-one-out same-class nearest distances. Labels need at least two examples and
observed leave-one-out predictions at the relevant vote level. Tied votes and
confidence below `--min-confidence` (default 0.65) yield an empty label.

## Outputs

- `embeddings.tsv` preserves the input schema and row order with corrected
  coordinates.
- `geometry.tsv` contains the same coordinates with one `id` column for the
  geometry CLI. The identifier encodes the batch UTF-8 byte length in decimal,
  a colon, the batch bytes and the cell ID. The length prefix makes the join
  reversible even when the batch or cell ID contains colons.
- `labels.tsv` contains `batch_id`, `cell_id`, `label`, `confidence` and `status`
  in input order. `reference` marks a provided annotation with confidence 1.
  `transferred` marks an accepted prediction. Empty labels carry an explanatory
  status such as `reference_unlabeled`, `no_anchor_support`,
  `ambiguous_vote`, `uncalibrated_label`, `outside_reference_support` or
  `low_confidence`.

## Interpretation and scale

Choose a reference with overlapping cell states and sufficient examples of the
classes to be transferred. A state absent from the reference can be rejected,
but novel cells close to a known state can still receive its label. Major
composition differences, strong shifts and biological effects confounded with
batch can create incorrect anchors or erase biological differences. Correction
applies to the supplied coordinates for exploratory geometry. Use the original
count layer and a sample-aware statistical design for differential testing.
Confidence is an empirical score estimated inside the reference. Evaluate
coverage and precision separately on held-out samples before using it as an
error-rate estimate.

The command uses exact searches and dense coordinates. Searches compare
reference cells against query cells, anchor positions against one another,
and labeled reference cells against one another during calibration. Runtime
grows quadratically in the sizes of those sets when they grow together. Start
with compact shared PCs for moderate-sized cohorts.
