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

## Many groups and variable sample depths

```bash
python3 scripts/benchmark.py generate --out target/many-groups \
  --genes 30000 --cells 10000 --groups 100 --samples 20 \
  --entries-per-cell 100 --depth-factors 1 2 5 10
python3 scripts/benchmark.py run --input target/many-groups --workload welch \
  --out target/welch-100
for budget in 1 1024; do
  python3 scripts/benchmark.py run --input target/many-groups --workload wilcoxon \
    --out "target/wilcoxon-$budget" --pvalue-method asymptotic --index-memory-mb "$budget"
done
cmp target/wilcoxon-{1,1024}/run-1/markers.tsv
```

One local release run on macOS arm64, four requested threads, top 20 per
group, one million nonzero entries and three million gene contrasts gave
the following observations. The two Wilcoxon tables were byte-identical.

| Method | Index budget, MiB | Wall seconds | Peak RSS, KiB |
| --- | ---: | ---: | ---: |
| Welch | N/A | 1.983 | 95,184 |
| Asymptotic Wilcoxon | 1024 | 0.323 | 72,464 |
| Asymptotic Wilcoxon | 1 | 0.297 | 65,760 |

These single observations include startup and I/O. They do not quantify
a speedup. The budget applies only to gene index entries. Correction uses
one log probability per gene and contrast. Welch accumulates statistics
directly from CSC and currently runs the accumulation sequentially.
Adaptive Wilcoxon can require thousands of permutations per rare gene
and contrast. Measure that mode separately for inference workloads.

For larger hosts, vary the group count to 500 and set 30,000 genes with
100,000 cells and 1,000 entries per cell, or one million cells and 500 to
2,000 entries per cell. Check disk and RAM capacity first. These larger
profiles were not run for this revision. Results for earlier revisions
below are historical baselines.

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

## Historical migration results

Both release binaries were built with Rust 1.100.0 on Linux x86-64
with an Intel Core i7-12700. The reference is kira-scg commit
`8caaeca` with kira-scio 0.1.0. The migrated build uses kira-scio 0.3.0.
Each workload ran twice per version on the same input. The second pair
used the reverse run order.
The table reports elapsed wall-time ranges and the maximum process RSS
observed in those two runs. PCA and marker commands requested four threads.

| Workload | Cells | Stored entries | Wall 0.1.0 (s) | Wall 0.3.0 (s) | Peak RSS 0.1.0 (KiB) | Peak RSS 0.3.0 (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PBMC3k PCA | 2,700 | 2,286,884 | 0.286-0.300 | 0.298-0.349 | 111,476 | 87,616 |
| PBMC68k PCA | 68,579 | 37,323,295 | 4.116-4.435 | 4.208-4.262 | 1,224,904 | 1,224,376 |
| Synthetic PCA | 20,000 | 1,200,000 | 0.167-0.246 | 0.174-0.178 | 56,184 | 50,244 |
| Synthetic PCA | 1,000,000 | 8,000,000 | 3.482-3.593 | 3.535-3.576 | 1,478,080 | 1,446,348 |
| Synthetic Welch | 1,000,000 | 8,000,000 | 1.484-1.557 | 1.530-1.543 | 400,072 | 367,548 |
| Synthetic Wilcoxon | 1,000,000 | 8,000,000 | 1.509-1.540 | 1.600-1.649 | 400,096 | 367,736 |
| Synthetic pseudobulk | 1,000,000 | 8,000,000 | 1.586-1.682 | 1.597-1.631 | 398,020 | 365,516 |

The million-cell PCA phase took 2.588-2.636 s with 0.1.0
and 2.547-2.571 s with 0.3.0. Its normalization phase
took 14-15 ms and 49-50 ms, respectively.
Normalization now builds and validates a replacement CSC matrix before
releasing the original. The benchmark inputs are unpacked MEX files.
PCA summaries, Welch and Wilcoxon marker tables, and pseudobulk Matrix
Market counts matched byte for byte across versions and runs.

The Tabula Muris Senis and public million-cell inputs remain reproduction
configurations. See [PCA optimization](PCA_OPTIMIZATION.md) for the original
projection comparison and [statistics](STATISTICS.md) and
[pseudobulk](PSEUDOBULK.md) for the original kernel comparisons.

## Million-cell Wilcoxon follow-up

The follow-up used the same unpacked synthetic MEX with 1,000,000 cells,
2,000 genes, and 8,000,000 stored entries. All release builds used Rust
1.100.0 on the host above. Each command requested four threads, used eight
clusters, and retained 20 markers per contrast. Processes were pinned to the
same four physical performance cores with `taskset -c 0,2,4,6`. Each build
ran twice, with the second round in reverse order.

| Build | Wall time (s) | Peak RSS (KiB) |
| --- | ---: | ---: |
| kira-scio 0.1.0, `8caaeca` | 1.528-1.615 | 400,204 |
| kira-scio 0.3.0, `a9719a4` | 1.530-1.546 | 368,084 |
| kira-scio 0.3.0 with Matrix Market line-buffer reuse | 1.475-1.483 | 366,560 |

Separate phase timings for the original and migrated builds put CSC
construction at 11 ms and 36 ms, respectively. The migration added row-index
conversion and validation in the kira-scio constructor after local
canonicalization. Wilcoxon testing took 65 ms before migration and 62-66 ms
after it. In the phase runs, Matrix Market coordinate decoding and assembly
took 657-691 ms, and metadata import took 506-540 ms.

Reusing one line buffer during coordinate decoding removes a temporary string
allocation per record while preserving CSC validation. The two follow-up
runs were 55 and 62 ms faster than the initial 0.3.0 build. Wilcoxon testing
took 63-70 ms with the buffer change. All six marker tables matched byte for
byte across the release runs.

### Native CSC indices for Matrix Market

The loader now assembles columns with `u32` row indices and `u64` offsets.
It sums duplicate counts and drops zeros while assembling each column, then
hands the buffers to the validating kira-scio constructor. The Matrix Market
path skips the prior full-matrix canonicalization scan and index conversion.

Two additional paired runs used the same synthetic input, core affinity,
thread count, and reverse run order as above.

| Build | Wall time (s) | Peak RSS (KiB) |
| --- | ---: | ---: |
| Line-buffer reuse, `e957607` | 1.518-1.606 | 366,284 |
| Line-buffer reuse and native CSC indices | 1.471-1.494 | 366,248 |

All four marker tables matched byte for byte. The native-index build was
faster in both pairs. The baseline varied by 89 ms between runs, so the
measured differences are specific to these runs.

## 10x HDF5 and H5AD loading

The `load` command was timed with release builds before (`ba60dd7`) and
after switching HDF5 input to native CSC buffers. The runs used the same
host, Rust version, core affinity, and reverse run order as above. Each
build loaded each file twice.

The gzip-compressed sparse fixtures encode the same synthetic matrix with
1,000,000 cells, 2,000 genes, and 8,000,000 entries. Counts use `u64`. The
10x file stores `u32` indices and offsets, and the H5AD files store signed
32-bit indices and offsets. The dense `f32` H5AD fixture uses the first
20,000 cells and has 160,000 nonzeros. Sparse H5AD loads used
`--expression-scale raw-integer`.

| Input | Wall before (s) | Wall after (s) | Peak RSS before (KiB) | Peak RSS after (KiB) |
| --- | ---: | ---: | ---: | ---: |
| 10x HDF5 | 0.480-0.495 | 0.4511-0.4514 | 258,172 | 227,412 |
| H5AD CSR | 0.753-0.757 | 0.736-0.740 | 260,492 | 229,100 |
| H5AD CSC | 1.049-1.096 | 0.990-1.005 | 361,876 | 299,520 |
| H5AD dense | 0.428-0.446 | 0.403-0.407 | 23,888 | 21,072 |

10x HDF5 and H5AD CSR can reuse the loaded index buffers as cell columns
after canonicalization. H5AD CSC transposes directly into native buffers,
and dense H5AD assembles them while reading blocks. Both builds produced
identical `load` summaries for each file. The interoperability tests
separately verify exact integer counts after export.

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

With kira-scio 0.3.0, the four sparse projections in the million-cell PCA
workload accounted for 359-366 ms of the PCA phase. Input loading
took 773-786 ms. The current CLI separately times QR, SVD and score
projection with `KIRA_STATS=1`. Re-measure these stages on the target host.

Million-cell pseudobulk aggregation took 22 ms in both migration runs.
For a larger number of marker contrasts, measure the correction and ranking
buffers independently of the gene index.
