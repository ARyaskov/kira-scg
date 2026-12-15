"""Measure the native pipeline with fresh directories and compare deterministic tables."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import statistics
import tempfile

from benchmark import measure, positive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/kira-scg"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeats", type=positive, default=3)
    parser.add_argument("--threads", type=positive, default=4)
    parser.add_argument("--signatures", type=Path, default=Path("signatures/human_pbmc.tsv"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    times, hashes = [], {}
    for trial in range(args.repeats):
        with tempfile.TemporaryDirectory(dir=args.out) as folder:
            out = Path(folder) / "result"
            command = [str(args.binary.resolve(strict=True)), "analyze", "--input", str(args.input),
                       "--out", str(out), "--signatures", str(args.signatures),
                       "--coerce-integral-counts", "--threads", str(args.threads),
                       "--plots", "all", "--checkpoint"]
            log = args.out / f"run-{trial + 1}.log"
            result = measure(command, log)
            if result["exit_code"]:
                raise SystemExit(f"Analysis failed, inspect {log}")
            summary = json.loads((out / "summary.json").read_text())
            result["stages"] = dict(summary["seconds"], output=summary["output_seconds"])
            times.append(result)
            for path in sorted(out.rglob("*.tsv")):
                with path.open("rb") as stream:
                    digest = hashlib.file_digest(stream, "sha256").hexdigest()
                if hashes.setdefault(str(path.relative_to(out)), digest) != digest:
                    raise SystemExit(f"Different repeat output in {path.name}")
    report = {
        "machine": platform.machine(), "os": platform.system(), "warmup": 0, "runs": times,
        "median_wall_s": statistics.median(t["wall_seconds"] for t in times),
        "peak_rss_kib": max((t["peak_rss_kib"] or 0 for t in times)) or None,
        "median_stage_s": {key: statistics.median(t["stages"][key] for t in times)
                           for key in times[0]["stages"]},
        "sha256": hashes,
    }
    (args.out / "measurements.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in ("runs", "sha256")}, indent=2))


if __name__ == "__main__":
    main()
