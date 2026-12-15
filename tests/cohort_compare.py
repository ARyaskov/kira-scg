"""Exercise the public CLI and score independent references by stable identifiers."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, f1_score
from sklearn.metrics.cluster import contingency_matrix
from sklearn.neighbors import NearestNeighbors

PBMC = ("pbmc3k", "pbmc10k", "pbmc68k")
PARTITIONS = (*PBMC, *(x + "-initial" for x in PBMC))
FIGURE = {
    "width": 640, "height": 400, "svg": False, "pdf": True,
    "theme": "publication", "show_legends": True, "label_clusters": True,
    "features": ["MS4A1", "CD3E", "CD14", "NKG7"],
    "layout": {"columns": 2, "gap": 16, "title": "PBMC3k  /  Single-cell RNA analysis",
               "panels": [{"plot": "umap_clusters", "label": "A  Cell clusters"},
                          {"plot": "feature_1_embedding", "label": "B  MS4A1 expression"},
                          {"plot": "qc_violin", "label": "C  Detected genes"},
                          {"plot": "marker_dotplot", "label": "D  Expression by cluster"}]},
}


def read(file, key):
    return pd.read_csv(file, sep="\t", keep_default_na=False).set_index(key, verify_integrity=True)


def align(frame, index):
    assert len(index) and index.is_unique, "Expected nonempty unique identifiers"
    assert len(frame) == len(index) and index.isin(frame.index).all(), "Cell IDs disagree"
    return frame.loc[index]


def run(*args):
    print(*args, flush=True)
    subprocess.run([opts.binary, *args], check=True)


def config(name, data):
    path = out / (name + ".json")
    path.write_text(json.dumps(data, indent=2))
    return path


def native(name):
    cohort = name.removesuffix("-exact").removesuffix("-initial")
    path = opts.mex if cohort == "pbmc3k" else opts.data / cohort
    common = ["--input", path, "--out", out / name, "--coerce-integral-counts"]
    if name in ("sct", "sct68k"):
        source = opts.mex if name == "sct" else opts.data / "pbmc68k"
        run("sct", "--input", source, "--out", out / name, "--coerce-integral-counts",
            "--hvg", "2000", "--pca-components", "20")
    elif name == "pancreas":
        cfg = {"filter": {"initial_min_cells": 3, "initial_min_genes": 1, "min_genes": 0,
                          "max_genes": 1000000, "max_mt": 1, "strict_mt": False}, "components": 30}
        run("pca", *common, "--threads", "4", "--no-h5ad", "--config", config(name, cfg))
    elif name == "pbmc3k":
        cfg = {"marker_min_detected": 0.01, "marker_min_log2fc": 0.1,
               "marker_top": None, "plots": FIGURE}
        run("analyze", *common, "--threads", "4", "--signatures", "signatures/human_pbmc.tsv",
            "--config", config(name, cfg))
        run("validate", "--input", out / name / "analysis.h5ad", "--out", out / "check")
    elif cohort in PBMC:
        extra = []
        if name.endswith(("-initial", "-exact")):
            cfg = {"filter": {"initial_cells_first": True, "min_genes": 0,
                              "max_genes": 1000000, "max_mt": 1, "strict_mt": False}}
            if name.endswith("-exact"):
                cfg.update(exact_pca=True, memory_budget_bytes=2**31)
            extra = ["--config", config(name, cfg)]
        run("analyze", *common, "--threads", "4", "--no-umap", "--no-h5ad", "--no-markers", *extra)
    else:
        raise ValueError(name)


def compare_pbmc(name):
    base = out / name
    ref = out / (name + "-r")
    groups = read(ref / "groups.tsv", "id")
    qc = align(read(base / "qc/cells.tsv", "barcode"), groups.index)
    assert np.array_equal(qc.counts, groups.counts), f"{name}: UMI counts disagree"
    assert np.array_equal(qc.detected, groups.genes), f"{name}: detected gene counts disagree"
    delta = float(np.abs(qc.mt_fraction - groups.mt / 100).max())
    assert delta < 1e-6
    genes = read(base / "hvg/genes.tsv", "gene_id")
    assert set(genes.index) == set((ref / "genes.txt").read_text().splitlines())
    hvg = set((ref / "variable.txt").read_text().splitlines())
    selected = set(genes.index[genes.selected])
    assert len(selected) == len(hvg) == 2000
    clusters = align(read(base / "clustering/clusters.tsv", "barcode"), groups.index).iloc[:, 0]
    a, b = groups.group.to_numpy(), clusters.to_numpy()
    table = contingency_matrix(a, b)
    i, j = linear_sum_assignment(-table)
    mapping = dict(zip(np.unique(a)[i].tolist(), np.unique(b)[j].tolist()))
    valid = min(table.shape) > 1
    return dict(cells=len(a), features=len(genes), mt_error=delta, hvg=len(selected & hvg),
                groups_seurat=table.shape[0], groups_kira=table.shape[1],
                ari=adjusted_rand_score(a, b) if valid else None,
                nmi=normalized_mutual_info_score(a, b) if valid else None,
                matched=int(table[i, j].sum()), mapping=mapping, counts=table.tolist())


def transfer():
    truth = read(opts.data / "truth.tsv", "id")
    pcs = align(read(out / "pancreas/embeddings.tsv", "id"), truth.index)
    joint = truth[["batch_id"]].join(pcs.iloc[:, :20])
    joint.insert(1, "cell_id", truth.index)
    joint.to_csv(out / "joint.tsv", sep="\t", index=False)
    train = truth.batch_id == "human1"
    meta = joint.loc[train, ["batch_id", "cell_id"]].join(truth.loc[train, ["label"]])
    meta.to_csv(out / "metadata.tsv", sep="\t", index=False)
    run("integrate", "--input", out / "joint.tsv", "--metadata", out / "metadata.tsv",
        "--reference-batch", "human1", "--out-dir", out / "integration")


def pooled(mapping):
    run("markers", "--input", out / "pbmc3k/analysis.h5ad", "--layer", "X",
        "--expression-scale", "log1p", "--fold-change", "seurat", "--pseudocount", "1",
        "--pvalue-method", "asymptotic", "--adjust-method", "bonferroni", "--min-pct", "0.01",
        "--min-log2fc", "0.1", "--group-by", "louvain", "--group", str(mapping[5]),
        "--reference", str(mapping[0]), "--reference", str(mapping[3]), "--contrast", "pairwise",
        "--out", out / "pooled")


def score_transfer():
    truth = read(opts.data / "truth.tsv", "id")
    train = truth.batch_id == "human1"
    test = truth.loc[~train, "label"]
    before = align(read(out / "joint.tsv", "cell_id"), truth.index)
    after = align(read(out / "integration/embeddings.tsv", "cell_id"), truth.index)
    native = align(read(out / "integration/labels.tsv", "cell_id"), truth.index)
    for frame in (before, after, native):
        assert np.array_equal(frame.batch_id, truth.batch_id)
    assert np.allclose(before.loc[train].iloc[:, 1:], after.loc[train].iloc[:, 1:], rtol=0, atol=1e-7)
    assert np.array_equal(truth.loc[train, "label"], native.loc[train, "label"])
    assert np.array_equal(native.loc[~train, "label"] != "", native.loc[~train, "status"] == "transferred")
    supplied = read(out / "metadata.tsv", "cell_id")
    assert supplied.index.equals(truth.index[train]), "Training metadata must contain only reference IDs"
    seurat = align(read(out / "transfer-r/predictions.tsv", "id"), test.index)

    def evaluate(predicted):
        accepted = predicted != ""
        correct = test == predicted
        return dict(accepted=int(accepted.sum()), correct=int(correct.sum()),
                    coverage=float(accepted.mean()), accuracy=float(correct.mean()),
                    conditional_accuracy=float(correct[accepted].mean()) if accepted.any() else None,
                    macro_f1=f1_score(test, predicted, labels=sorted(test.unique()), average="macro"),
                    per_type=pd.crosstab(test.rename("truth"), predicted.rename("call")).to_dict())

    def geometry(frame):
        nn = NearestNeighbors(n_neighbors=15).fit(frame.iloc[:, 1:]).kneighbors(return_distance=False)
        batches = truth.batch_id.to_numpy()
        labels = truth.label.to_numpy()
        return dict(cross_batch=float(np.mean(batches[nn] != batches[:, None])),
                    same_type=float(np.mean(labels[nn] == labels[:, None])))

    accepted = native.loc[~train, "label"] != ""
    hits = seurat.label == test
    return dict(reference=int(train.sum()), query=len(test), kira=evaluate(native.loc[~train, "label"]),
                seurat_correct_on_kira_calls=int(hits[accepted].sum()),
                seurat_correct_on_kira_abstentions=int(hits[~accepted].sum()),
                seurat=evaluate(seurat.label), before=geometry(before), after=geometry(after),
                statuses=native.loc[~train, "status"].value_counts().to_dict())


def score_sct(name):
    ref = out / (name + "-r")
    genes = (ref / "sct_ids.txt").read_text().splitlines()
    cells = (ref / "sct_cells.txt").read_text().splitlines()
    matrix = np.fromfile(ref / "residuals.bin", dtype="<f8").reshape((len(genes), len(cells)), order="F")
    observed = read(out / name / "residuals.tsv", "gene_id")
    assert observed.columns.tolist() == cells and len(genes) == len(set(genes)) == len(observed) == 2000
    common = observed.index.intersection(genes)
    a = observed.loc[common].to_numpy()
    b = pd.DataFrame(matrix, index=genes).loc[common].to_numpy()
    assert len(common) and np.isfinite(matrix).all() and np.isfinite(observed.to_numpy()).all()
    assert len(cells) == len(set(cells)) and len(cells) > 1

    def normalized(x):
        z = x - x.mean(axis=1, keepdims=True)
        return z / np.linalg.norm(z, axis=1, keepdims=True)
    correlations = (normalized(a) * normalized(b)).sum(axis=1)
    return dict(cells=len(cells), common=len(common), median=float(np.median(correlations)),
                p05=float(np.quantile(correlations, 0.05)), rmse=float(np.sqrt(np.mean((a-b)**2))))


def score_tutorial(mapping):
    expected = ["Naive CD4 T cells", "CD14-positive monocytes", "Memory CD4 T cells", "B cells",
                "CD8 T cells", "FCGR3A-positive monocytes", "NK cells", "Dendritic cells", "Platelets"]
    annotations = json.loads((out / "pbmc3k/annotation/annotations.json").read_text())
    calls = {r["cluster"]: r["cell_type"] for r in annotations}
    names = {label: calls[mapping[i]] for i, label in enumerate(expected)}
    native = read(out / "pooled/markers.tsv", "gene_id")
    ref = read(out / "pbmc3k-r/contrast.tsv", "id")
    shared = native.join(ref, how="inner")
    groups = read(out / "pbmc3k/clustering/clusters.tsv", "barcode").iloc[:, 0]
    assert (native.n_group == (groups == mapping[5]).sum()).all()
    assert (native.n_reference == groups.isin([mapping[0], mapping[3]]).sum()).all()
    assert not shared.empty and np.isfinite(shared[["log2_fold_change", "avg_log2FC"]]).all().all()
    return dict(calls=names, correct=sum(a == b for a, b in names.items()),
                group=int(native.n_group.iloc[0]), reference=int(native.n_reference.iloc[0]),
                genes_kira=len(native), genes_seurat=len(ref), common=len(shared),
                spearman=float(spearmanr(shared.log2_fold_change, shared.avg_log2FC).statistic))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("binary", "mex", "data", "out"):
        parser.add_argument("--" + arg, required=True, type=Path)
    stages = [*PARTITIONS, "pbmc3k-initial-exact", "pancreas", "sct", "sct68k",
              "transfer", "pooled", "score"]
    parser.add_argument("--stages", nargs="+", choices=stages, default=stages)
    opts = parser.parse_args()
    out = opts.out
    out.mkdir(exist_ok=True, parents=True)
    for stage in opts.stages:
        if stage == "transfer":
            transfer()
        elif stage == "pooled":
            pooled(compare_pbmc("pbmc3k")["mapping"])
        elif stage == "score":
            report = {tag: compare_pbmc(tag) for tag in PARTITIONS}
            key = "pbmc3k-initial"
            control = read(out / (key + "-r/controls.tsv"), "id")
            labels = align(read(out / key / "clustering/clusters.tsv", "barcode"), control.index)
            exact = align(read(out / (key + "-exact/clustering/clusters.tsv"), "barcode"), control.index)
            default = align(read(out / (key + "-r/groups.tsv"), "id"), control.index)
            assert np.array_equal(default.group, control.annoy_0)
            report["controls"] = {
                k: dict(groups=int(v.nunique()), vs_kira=adjusted_rand_score(labels.iloc[:, 0], v),
                        vs_default=adjusted_rand_score(control.annoy_0, v),
                        vs_kira_exact=adjusted_rand_score(exact.iloc[:, 0], v))
                for k, v in control.items()}
            report["tutorial"] = score_tutorial(report["pbmc3k"]["mapping"])
            for model in ("sct", "sct68k"):
                report[model] = score_sct(model)
            report["transfer"] = score_transfer()
            (out / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        else:
            native(stage)
