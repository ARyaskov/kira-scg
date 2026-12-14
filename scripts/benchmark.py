"""Generate reproducible sparse fixtures and time the built kira-scg CLI."""

import argparse
import json
import os
import platform
import random
import re
import subprocess
import sys
import time
from pathlib import Path


def positive(text):
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError("value must be positive")
    return value


def generate(args):
    if args.entries_per_cell > args.genes:
        raise SystemExit("entries per cell cannot exceed the gene count")
    args.out.mkdir(parents=True)
    rng = random.Random(args.seed)
    with (args.out / "barcodes.tsv").open("w", encoding="utf-8", newline="\n") as barcodes:
        for cell in range(1, args.cells + 1):
            barcodes.write(f"cell_{cell}\n")
    with (args.out / "features.tsv").open("w", encoding="utf-8", newline="\n") as features:
        for gene in range(1, args.genes + 1):
            features.write(f"gene_{gene}\tgene_{gene}\tGene Expression\n")
    with (args.out / "matrix.mtx").open("w", encoding="utf-8", newline="\n") as matrix:
        matrix.write("%%MatrixMarket matrix coordinate integer general\n")
        matrix.write(f"{args.genes} {args.cells} {args.cells * args.entries_per_cell}\n")
        for cell in range(1, args.cells + 1):
            sample = ((cell - 1) // args.groups) % args.samples
            depth = args.depth_factors[sample % len(args.depth_factors)]
            for gene in sorted(rng.sample(range(1, args.genes + 1), args.entries_per_cell)):
                matrix.write(f"{gene} {cell} {depth * rng.randrange(1, 41)}\n")
    with (args.out / "metadata.tsv").open("w", encoding="utf-8", newline="\n") as metadata:
        metadata.write("barcode\tcluster\tsample_id\tdonor_id\tcondition\tbatch\n")
        for index in range(args.cells):
            cluster = index % args.groups
            sample = (index // args.groups) % args.samples
            metadata.write(
                f"cell_{index + 1}\tcluster_{cluster}\tsample_{sample}\t"
                f"donor_{sample}\tcondition_{sample % 2}\tbatch_{sample // 2 % 2}\n"
            )
    record = {
        "cells": args.cells,
        "genes": args.genes,
        "entries_per_cell": args.entries_per_cell,
        "depth_factors": args.depth_factors,
        "clusters": args.groups,
        "samples": args.samples,
        "seed": args.seed,
        "python": platform.python_version(),
    }
    (args.out / "fixture.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def convert_legacy_10x(args):
    """Wrap a Cell Ranger v2 genome group in the current Cell Ranger layout."""
    import h5py

    with h5py.File(args.input, "r") as source, h5py.File(args.out, "x") as output:
        original = source[args.genome]
        matrix = output.create_group("matrix")
        for key in ("shape", "indices", "indptr", "data", "barcodes"):
            original.copy(key, matrix)
        features = matrix.create_group("features")
        original.copy("genes", features, name="id")
        original.copy("gene_names", features, name="name")
        kinds = features.create_dataset("feature_type", shape=features["id"].shape, dtype="S15")
        kinds[:] = b"Gene Expression"


def command(args, output):
    binary = args.binary.resolve(strict=True)
    input_path = args.input.resolve(strict=True)
    base = ["--input", str(input_path)]
    if args.layer:
        base += ["--layer", args.layer]
    if args.expression_scale:
        base += ["--expression-scale", args.expression_scale]
    if args.workload == "pca":
        return [
            str(binary), "qc", *base, "--out", str(output / "summary.json"),
            "--min-genes", "1", "--min-cells", "1", "--normalize",
            "--hvg-mode", "scanpy-seurat", "--hvg-top", str(args.hvg_top),
            "--pca", "--pca-components", str(args.components), "--threads", str(args.threads),
        ]

    metadata = args.metadata or (input_path / "metadata.tsv" if input_path.is_dir() else None)
    if metadata is not None:
        base += ["--metadata", str(metadata.resolve(strict=True))]
    if args.workload == "pseudobulk":
        return [
            str(binary), "pseudobulk", *base, "--group-by", args.group_by or "cluster,sample_id",
            "--min-cells", str(args.min_cells), "--out", str(output),
        ]
    return [
        str(binary), "markers", *base, "--group-by", args.group_by or "cluster",
        *(["--pvalue-method", args.pvalue_method, "--index-memory-mb", str(args.index_memory_mb)]
          if args.workload == "wilcoxon" else []),
        "--method", args.workload, "--top", str(args.top), "--threads", str(args.threads),
        "--out", str(output),
    ]


def measure(argv, log_path):
    env = dict(os.environ, KIRA_STATS="1")
    start = time.perf_counter()
    usage = None
    with log_path.open("wb") as log, subprocess.Popen(
        argv, env=env, stdout=log, stderr=subprocess.STDOUT,
    ) as process:
        if hasattr(os, "wait4"):
            _, status, usage = os.wait4(process.pid, 0)
            process.returncode = os.waitstatus_to_exitcode(status)
        else:
            process.wait()
    elapsed = time.perf_counter() - start
    phases = re.findall(
        r"^\[kira-scg\] (\S+) (\d+)ms",
        log_path.read_text(encoding="utf-8", errors="replace"),
        re.MULTILINE,
    )
    return {
        "argv": argv,
        "exit_code": process.returncode,
        "wall_seconds": elapsed,
        "user_seconds": usage.ru_utime if usage else None,
        "system_seconds": usage.ru_stime if usage else None,
        "peak_rss_kib": (
            usage.ru_maxrss // (1024 if sys.platform == "darwin" else 1)
            if usage is not None and sys.platform in {"linux", "darwin"}
            else None
        ),
        "phases_ms": [{"name": name, "duration": int(ms)} for name, ms in phases],
        "log": str(log_path),
    }


def run(args):
    args.out.mkdir(parents=True)
    results = []
    for trial in range(1, args.repeats + 1):
        output = args.out / f"run-{trial}"
        output.mkdir()
        result = measure(command(args, output), args.out / f"run-{trial}.log")
        results.append(result)
        report = {
            "platform": platform.platform(),
            "architecture": platform.machine(),
            "python": platform.python_version(),
            "runs": results,
        }
        (args.out / "measurements.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8",
        )
        if result["exit_code"] != 0:
            raise SystemExit(f"kira-scg exited with {result['exit_code']}. See {result['log']}")
    print(args.out / "measurements.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)

    fixture = commands.add_parser("generate", help="write a synthetic 10x MEX fixture")
    fixture.add_argument("--out", type=Path, required=True)
    fixture.add_argument("--cells", type=positive, default=20_000)
    fixture.add_argument("--genes", type=positive, default=2_000)
    fixture.add_argument("--entries-per-cell", type=positive, default=60)
    fixture.add_argument("--groups", type=positive, default=8)
    fixture.add_argument("--samples", type=positive, default=16)
    fixture.add_argument("--depth-factors", nargs="+", type=positive, default=[1],
                         help="multiply counts by these factors cyclically across samples")
    fixture.add_argument("--seed", type=int, default=741)
    fixture.set_defaults(action=generate)

    benchmark = commands.add_parser("run", help="run one workload and record measurements")
    benchmark.add_argument("--binary", type=Path, default=Path("target/release/kira-scg"))
    benchmark.add_argument("--input", type=Path, required=True)
    benchmark.add_argument("--out", type=Path, required=True)
    benchmark.add_argument("--workload", choices=("pca", "welch", "wilcoxon", "pseudobulk"), required=True)
    benchmark.add_argument("--metadata", type=Path)
    benchmark.add_argument("--layer")
    benchmark.add_argument("--expression-scale")
    benchmark.add_argument("--group-by")
    benchmark.add_argument("--min-cells", type=positive, default=10)
    benchmark.add_argument("--top", type=positive, default=20)
    benchmark.add_argument("--threads", type=positive, default=4)
    benchmark.add_argument("--hvg-top", type=positive, default=2_000)
    benchmark.add_argument("--components", type=positive, default=30)
    benchmark.add_argument("--pvalue-method", choices=("auto", "asymptotic", "exact", "permutation"),
                           default="auto")
    benchmark.add_argument("--index-memory-mb", type=positive, default=1024)
    benchmark.add_argument("--repeats", type=positive, default=1)
    benchmark.set_defaults(action=run)

    convert = commands.add_parser("convert-legacy-10x", help="convert an older Cell Ranger HDF5 file")
    convert.add_argument("--input", type=Path, required=True)
    convert.add_argument("--out", type=Path, required=True)
    convert.add_argument("--genome", required=True)
    convert.set_defaults(action=convert_legacy_10x)

    args = parser.parse_args()
    args.action(args)


if __name__ == "__main__":
    main()
