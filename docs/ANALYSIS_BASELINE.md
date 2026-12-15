# Pre-implementation baseline

At 8037a10 on Apple M1 (arm64, 8 GiB, macOS 27.0.1), the all-feature
suite passed 49 tests. Rust 1.100.1 was available while rustup fetched
the repository pin. Cargo.lock was unchanged. In a clean archive:

```sh
CARGO_PROFILE_DEV_DEBUG=0 CARGO_INCREMENTAL=0 cargo +1.100.1 test --locked --all-features
cargo +1.100.1 build --release --locked
python3 scripts/benchmark.py run --workload pca --input filtered_gene_bc_matrices/hg19 \
  --threads 4 --out timing --repeats 3
```

Using the PBMC3k archive in [BENCHMARKS.md](BENCHMARKS.md), elapsed
seconds were 0.7290, 0.2123 and 0.2099 in order, with no warmup.
Peak RSS was 55,136 KiB. Median elapsed time was 0.2123 s.
This measures the existing QC command with 2,000 dispersion HVGs
and 30 centered PCs, including startup and summary output.
The original PCA did not scale genes. The existing marker path used
only defined tests as the multiple-testing family. No graph or layout
was computed, and the original PBMC checks used a different QC policy.
