"""Compare matched-filter agreement and within-method stability on common cells."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

FILTERS = {
    "initial": dict(min_genes=0, max_genes=1000000, max_mt=1, strict_mt=False),
    "moderate": dict(max_genes=5000, max_mt=0.1),
    "tutorial": {},
}
SOURCES = ("pbmc3k", "pbmc68k", "pbmc10k")


def table(path, key):
    return pd.read_csv(path, sep="\t", keep_default_na=False).set_index(key, verify_integrity=True)


def ari(a, b):
    if min(a.nunique(), b.nunique()) < 2:
        return None
    return adjusted_rand_score(a, b)


def analyze(args, source, mode):
    name = source + ("" if mode == "tutorial" else "-" + mode)
    path = args.mex if source == "pbmc3k" else args.data / source
    ref = table(args.out / (name + "-r/groups.tsv"), "id")
    result = {"seurat": ref.group}
    summaries = []
    for stage in ("before", "after"):
        dest = args.out / (name + "-" + stage)
        cfg = dest.with_suffix(".json")
        if not args.score_only and not (stage == "before" and args.reuse_before):
            cfg.write_text(json.dumps({"filter": dict(initial_cells_first=True, **FILTERS[mode])}))
            subprocess.run([getattr(args, stage), "analyze", "--input", path, "--out", dest,
                            "--coerce-integral-counts", "--threads", "4", "--no-umap",
                            "--no-h5ad", "--no-markers", "--config", cfg,
                            *(["--stable-clustering"] if stage == "after" else [])], check=True)
        qc = table(dest / "qc/cells.tsv", "barcode")
        labels = table(dest / "clustering/clusters.tsv", "barcode").iloc[:, 0]
        if set(qc.index) != set(ref.index) or set(labels.index) != set(ref.index):
            raise ValueError(f"{name}: retained cells disagree")
        qc = qc.loc[ref.index]
        np.testing.assert_array_equal(qc.counts, ref.counts)
        np.testing.assert_array_equal(qc.detected, ref.genes)
        np.testing.assert_allclose(qc.mt_fraction, ref.mt / 100, rtol=0, atol=1e-6)
        result[stage] = labels.loc[ref.index]
        summaries.append(json.loads((dest / "clustering/summary.json").read_text())[0])
    old, new = summaries
    if old["starts"] != new["starts"]:
        raise ValueError(f"{name}: optimizer starts changed")
    agreement = new.get("mean_agreement")
    if not agreement or len(agreement) != len(new["starts"]) or not np.isfinite(agreement).all():
        raise ValueError(f"{name}: missing or invalid QC perturbation scores")
    if agreement[new["selected_start"]] != max(agreement):
        raise ValueError(f"{name}: selected start is not representative")
    return result, dict(cells=len(ref), groups={k: v.nunique() for k, v in result.items()},
                        before=ari(result["before"], ref.group), after=ari(result["after"], ref.group),
                        selection=new["selected_start"], agreement=max(agreement))


def compare(args, source):
    labels, matched, stability = {}, {}, {}
    for mode in FILTERS:
        labels[mode], matched[mode] = analyze(args, source, mode)
        print(source, mode, matched[mode], flush=True)
    for a, b in combinations(FILTERS, 2):
        common = labels[a]["seurat"].index.intersection(labels[b]["seurat"].index)
        if not len(common):
            raise ValueError(f"{source}: no shared cells")
        scores = {method: ari(left.loc[common], labels[b][method].loc[common])
                  for method, left in labels[a].items()}
        stability[a + "_" + b] = dict(cells=len(common), **scores)
        print(source, a, b, scores, flush=True)
    return dict(vs_seurat=matched, stability=stability)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data", "mex", "before", "after", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--score-only", action="store_true")
    parser.add_argument("--reuse-before", action="store_true")
    args = parser.parse_args()
    report = {source: compare(args, source) for source in SOURCES}
    (args.out / "stability.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
