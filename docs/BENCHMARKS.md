# Reproducing benchmarks

Build a release binary, generate a synthetic input, then run the workloads.
The generator and timing runner use only the Python standard library and work
offline. The default synthetic generator uses Python's `Random(741)` and
writes counts, barcodes, features, metadata, and the fixture parameters.
Run each binary with the same input and options on an otherwise idle host.

```bash
cargo build --release --locked
python3 scripts/benchmark.py generate --out target/bench-small
python3 scripts/benchmark.py generate --out target/bench-million \
  --cells 1000000 --genes 2000 --entries-per-cell 8
python3 scripts/benchmark.py run --input target/bench-million --workload pca \
  --out target/bench-pca --threads 4 --repeats 2
python3 scripts/benchmark.py run --input target/bench-million --workload wilcoxon \
  --out target/bench-markers --threads 4
python3 scripts/benchmark.py run --input target/bench-million --workload pseudobulk \
  --out target/bench-pseudobulk
```

Use `--binary /path/to/kira-scg` for a locally built reference revision.
The PCA command uses Scanpy Seurat HVG selection and defaults to 2,000 HVGs,
30 principal components, 10 oversampling columns, and one power iteration.
Marker runs use eight synthetic clusters and retain 20 markers per contrast.
The pseudobulk run groups by cluster and one of 16 synthetic samples.
These deterministic labels are workload partitions.

Each run records command wall time, user and system CPU time when supported,
peak RSS in KiB on Linux or macOS, and the phases emitted by `KIRA_STATS=1`.
The JSON also records the command and exit code, and the run directory retains
the CLI outputs for equivalence checks. On Windows, the timing runner records
wall time and leaves unsupported resource measurements null. Use fresh
output directories for benchmark runs.

## Public inputs

Use the filtered counts archives and keep downloads outside Git. For PBMC MEX
archives, extract the files and point `--input` to the directory containing
`matrix.mtx`, `barcodes.tsv`, and `genes.tsv`. For H5AD inputs without
KIRA provenance, add the appropriate `--layer` and `--expression-scale`
flags after verifying which matrix contains raw counts.

| Input | Acquisition | License |
| --- | --- | --- |
| PBMC3k | [10x dataset page](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) and [filtered MEX archive](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) | CC BY 4.0 |
| PBMC68k | [10x dataset page](https://www.10xgenomics.com/datasets/fresh-68-k-pbm-cs-donor-a-1-standard-1-1-0) and [filtered MEX archive](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz) | CC BY 4.0 |
| Tabula Muris Senis FACS, approximately 111,000 cells | [Figshare release](https://doi.org/10.6084/m9.figshare.8273102.v3) and [FACS raw H5AD](https://ndownloader.figshare.com/files/23939711) | The release metadata does not specify a license |
| 1.3 million E18 mouse brain cells | [10x dataset page](https://www.10xgenomics.com/datasets/1-3-million-brain-cells-from-e-18-mice-2-standard-1-3-0), filtered aggregation HDF5 | CC BY 4.0 |

SHA-256 of the archives used for the measured PBMC runs:

```text
847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5  pbmc3k_filtered_gene_bc_matrices.tar.gz
3f35f37ff344bc9b32f97cd003ac986ebb9b5d7f31006c53dff4cb38da267931  fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz
```

The Figshare release publishes MD5 `475e6e2a8f806d78efc28530effdd8d1` for
the FACS raw H5AD file.

Older H5AD dataframe encodings can be upgraded by reading the raw FACS file
with the pinned AnnData version and writing it to a new file before benchmarking.
For Cell Ranger v2 HDF5, the optional converter copies the selected genome's
CSC buffers into the supported layout without changing their data types. It
requires h5py, which is included when installing the Python reference tools.

```bash
python3 scripts/benchmark.py convert-legacy-10x --genome mm10 \
  --input filtered_gene_bc_matrices_h5.h5 --out target/brain-counts.h5
python3 scripts/benchmark.py run --input target/brain-counts.h5 \
  --workload pca --out target/brain-pca
```

For marker or pseudobulk benchmarks using public input, supply metadata
with the exact input barcodes using `--metadata`, or select existing
H5AD annotations with `--group-by`. To benchmark pseudobulk, provide
a categorical biological sample identifier named `sample_id` and select a
layer with exact integer count provenance.

## Observed results

One runtime measurement per public input and build, using the host and PCA
configuration in [PCA optimization](PCA_OPTIMIZATION.md). CPU time is the sum
of user and system CPU time. The reference was built from
`29f0dd5273afbe6d47a0c9573f298079da5e3c69`.

| Dataset | Cells | Stored entries | Build | Wall (s) | CPU (s) | PCA phase (s) | Peak RSS (KiB) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| PBMC3k | 2,700 | 2,286,884 | Baseline | 0.409 | 0.986 | 0.201 | 109,636 |
| PBMC3k | 2,700 | 2,286,884 | Optimized | 0.295 | 0.470 | 0.073 | 110,348 |
| PBMC68k | 68,579 | 37,323,295 | Baseline | 5.310 | 11.513 | 2.052 | 1,223,088 |
| PBMC68k | 68,579 | 37,323,295 | Optimized | 4.064 | 6.045 | 0.767 | 1,224,056 |

Synthetic PCA measurements include 1,000,000 cells and 2,000 selected features.
Marker and pseudobulk measurements are in [statistics](STATISTICS.md) and
[pseudobulk](PSEUDOBULK.md). The two larger public datasets are reproduction
configurations. The measured million-cell runs use the synthetic fixture.

## Scientific reference checks

The CI reference job pins AnnData 0.12.10 and Scanpy 1.11.5 to the project's
existing interoperability versions, with NumPy 2.5.5 and SciPy 1.18.1.
The R reference job pins Seurat 6.0.1 and Presto 1.1.0. These packages are
test dependencies. To run the Python checks from the repository root:

```bash
python3 -m pip install -r tests/requirements-interop.txt
python3 tests/h5ad_interop.py target/release/kira-scg
python3 tests/input_10x.py target/release/kira-scg
python3 tests/hvg_scanpy.py target/release/kira-scg
python3 tests/pca_interop.py target/release/kira-scg
python3 tests/markers_interop.py target/release/kira-scg
```

Run `tests/h5ad_interop.R` and `tests/markers_interop.R` with `Rscript`
and the same binary path for the R comparison. The workflow records the
reference package installation commands. Marker parity checks use aligned
tie and continuity settings. Globally tied genes and Welch tests with zero
variance in both groups have a status and a missing p-value. Independent
tools may assign different p-values to those genes.

## Remaining profiling work

On the million-cell fixture, the four blocked sparse products accounted for
370 to 462 ms of the 2.59 to 2.78 second PCA phase. Measure orthogonalization,
SVD, score multiplication, and result materialization separately before
choosing the next PCA optimization. Peak RSS was about 1.41 GiB in both
builds, so memory work should track overlapping sketch and score buffers.

The million-cell marker index and tests accounted for 143 ms of the 1.54
second command, and pseudobulk aggregation accounted for 21 ms of its 1.35
second command. Time decoding and barcode alignment separately to localize
the remaining cost. For large numbers of contrasts, measure the family and
ranking buffers independently of the gene index.
