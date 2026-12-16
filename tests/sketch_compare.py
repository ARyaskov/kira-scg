"""Compare native sketch and projection outputs against the Seurat oracle."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

import numpy as np


def keyed(path, key):
    with path.open(newline="") as stream:
        entries = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            value = row[key]
            if not value or value in entries:
                raise ValueError(f"{path}: invalid or duplicate key {value!r}")
            entries[value] = row
    if not entries:
        raise ValueError(f"{path}: empty result")
    return entries


def ranks(values):
    order = np.argsort(values, kind="stable")
    rank = np.empty(len(order), dtype=float)
    breaks = np.flatnonzero(np.diff(values[order])) + 1
    bounds = [0, *breaks, len(order)]
    for start, end in zip(bounds, bounds[1:]):
        rank[order[start:end]] = (start + end - 1) / 2
    return rank


def pairs(counts):
    return sum(n * (n - 1) // 2 for n in counts)


def adjusted_rand(left, right):
    total = pairs([len(left)])
    left_pairs = pairs(Counter(left).values())
    right_pairs = pairs(Counter(right).values())
    shared = pairs(Counter(zip(left, right)).values())
    chance = 2 * left_pairs * right_pairs
    denominator = (left_pairs + right_pairs) * total - chance
    return (2 * shared * total - chance) / denominator if denominator else 1.0


def geometry(left, right):
    left = left - left.mean(axis=0)
    right = right - right.mean(axis=0)
    l, ls, _ = np.linalg.svd(left, full_matrices=False)
    r, rs, _ = np.linalg.svd(right, full_matrices=False)
    l = l[:, ls > ls[0] * max(left.shape) * np.finfo(float).eps]
    r = r[:, rs > rs[0] * max(right.shape) * np.finfo(float).eps]
    canonical = np.linalg.svd(l.T @ r, compute_uv=False)
    # Orthogonal Procrustes similarity is sign- and rotation-invariant.
    affinity = np.linalg.svd(left.T @ right, compute_uv=False).sum()
    scale = np.linalg.norm(left) * np.linalg.norm(right)
    return {
        "pca_canonical_correlations": canonical.tolist(),
        "pca_procrustes_similarity": float(affinity / scale) if scale else None,
    }


def read_scores(rows, count, prefix):
    matrix = np.array(
        [[float(row[f"{prefix}{j}"]) for j in range(1, count + 1)] for row in rows]
    )
    if not np.isfinite(matrix).all():
        raise ValueError("projection contains nonfinite coordinates")
    return matrix


def compare(fit, projected, seurat, fixed_selection):
    native_draw = keyed(fit / "sketch.tsv", "barcode")
    native_sketch = keyed(fit / "sketch_coordinates.tsv", "barcode")
    native_pred = keyed(projected / "projected.tsv", "barcode")
    seurat_draw = keyed(seurat / "scores.tsv", "id")
    seurat_pred = keyed(seurat / "projected.tsv", "id")
    keys = list(native_draw)
    if list(native_pred) != keys or set(seurat_draw) != set(keys) or set(seurat_pred) != set(keys):
        raise ValueError("projection or sketch cell identities disagree")
    native_selected = {key for key in keys if native_draw[key]["selected"] == "true"}
    seurat_selected = {key for key in keys if seurat_draw[key]["selected"] == "TRUE"}
    if set(native_sketch) != native_selected or len(native_selected) != len(seurat_selected):
        raise ValueError("native and Seurat sketch sizes or selected identities disagree")
    if fixed_selection and native_selected != seurat_selected:
        raise ValueError("fixed-selection control must use the native sketch members")
    if any(native_sketch[key] != native_pred[key] for key in native_selected):
        raise ValueError("the native full projection changed reference cells")
    left = np.array([float(native_draw[key]["leverage"]) for key in keys])
    if not np.isfinite(left).all():
        raise ValueError("nonfinite native leverage score")
    rho = None
    if not fixed_selection:
        right = np.array([float(seurat_draw[key]["leverage"]) for key in keys])
        if not np.isfinite(right).all():
            raise ValueError("nonfinite reference leverage score")
        if np.ptp(left) <= 0 or np.ptp(right) <= 0:
            raise ValueError("constant leverage scores cannot be ranked")
        rho = float(np.corrcoef(ranks(left), ranks(right))[0, 1])
    if not np.isfinite([[float(row["UMAP1"]), float(row["UMAP2"])] for row in native_pred.values()]).all():
        raise ValueError("nonfinite native UMAP prediction")
    shared = len(native_selected & seurat_selected)

    def compare_group(subset):
        n = len(subset)
        l_rows = [native_pred[key] for key in subset]
        r_rows = [seurat_pred[key] for key in subset]
        l_count = sum(field.startswith("PC") for field in l_rows[0])
        r_count = sum(field.startswith("fullpca_") for field in r_rows[0])
        count = min(l_count, r_count)
        if count == 0:
            raise ValueError("missing PCA scores")
        l_labels = [row["cluster"] for row in l_rows]
        r_labels = [row["cluster"] for row in r_rows]
        if not all(l_labels) or not all(r_labels):
            raise ValueError("invalid cluster assignments")
        return dict(
            cells=n,
            pcs=count,
            native_clusters=len(set(l_labels)),
            seurat_clusters=len(set(r_labels)),
            cluster_ari=adjusted_rand(l_labels, r_labels),
            **geometry(read_scores(l_rows, count, "PC"),
                       read_scores(r_rows, count, "fullpca_")),
        )

    held_out = [key for key in keys if key not in native_selected | seurat_selected]
    if len(held_out) < 2:
        raise ValueError("too few cells held out by both methods")
    return dict(
        sketch_cells=len(native_selected),
        common_selected_cells=shared,
        selection_jaccard=shared / len(native_selected | seurat_selected),
        leverage_spearman=rho,
        native_leverage_sum=float(left.sum()),
        all_cells=compare_group(keys),
        held_out_by_both=compare_group(held_out),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fit", required=True, type=Path)
    cli.add_argument("--projected", required=True, type=Path)
    cli.add_argument("--seurat", required=True, type=Path)
    cli.add_argument("--fixed-selection", action="store_true")
    args = cli.parse_args()
    summary = compare(args.fit, args.projected, args.seurat, args.fixed_selection)
    print(json.dumps(summary, indent=2, allow_nan=False))
