"""Compare native split and join to Assay5 using a deterministic grouping."""
import csv
import json
from pathlib import Path
import subprocess
import sys

binary, source, out = (Path(p).resolve() for p in sys.argv[1:])
out.mkdir(parents=True)
barcodes = (source / "barcodes.tsv").read_text().splitlines()
with (out / "groups.tsv").open("w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["barcode", "group"])
    writer.writerows(reversed([(c, "AB"[i % 2]) for i, c in enumerate(barcodes)]))
(out / "manifest.json").write_text(json.dumps([
    dict(assay="RNA", layer="counts", input=str(source), coerce_integral_counts=True)
]))


def run(*args):
    subprocess.run([binary, "layers", *args], cwd=out, check=True)


run("create", "--manifest", "manifest.json", "--out", "full.scg")
run("split", "--input", "full.scg", "--assay", "RNA", "--layers", "counts",
    "--groups", "groups.tsv", "--out", "split.scg")
run("join", "--input", "split.scg", "--assay", "RNA", "--layers", "counts.B,counts.A",
    "--name", "counts", "--out", "joined.scg")
for layer in ("counts", "counts.A", "counts.B"):
    run("export", "--input", "joined.scg" if layer == "counts" else "split.scg",
        "--assay", "RNA", "--layer", layer, "--out", layer)
subprocess.run(["Rscript", "--vanilla", Path(__file__).with_name("layers_reference.R"),
                source, out], check=True)
