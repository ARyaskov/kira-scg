"""Compare the persisted PBMC3k analysis with independent Seurat 6.0.1 arrays."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import anndata as ad
import numpy as np
from scipy import linalg, sparse
from scipy.io import mmwrite
from scipy.optimize import linear_sum_assignment
from sklearn.manifold import trustworthiness
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.metrics.cluster import contingency_matrix


def read_table(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def read_sparse(ref, key, shape):
    # CSC genes by cells in R is CSR cells by genes in AnnData. R transposes
    # cell graphs explicitly so directed KNN rows retain their orientation.
    parts = [np.fromfile(ref / f"{key}.{suffix}", dtype=kind)
             for suffix, kind in [("x", "<f8"), ("i", "<i4"), ("p", "<i4")]]
    matrix = sparse.csr_matrix(tuple(parts), shape=shape)
    matrix.check_format(full_check=True)
    assert np.isfinite(matrix.data).all()
    return matrix


def top_markers(rows, field):
    groups = {}
    for row in rows:
        hits = groups.setdefault(row["cluster"], [])
        if len(hits) < 20:
            hits.append(row[field])
    return groups


def cross_cluster(graph, ids, scratch, binary):
    """Compare optimizers on identical f32 weights, independently of PCA."""
    graph = graph.astype(np.float32).tocsr()
    graph.sort_indices()
    assert (graph != graph.T).nnz == 0
    path = scratch / "graph.json"
    path.write_text(json.dumps(dict(
        format="kira-scg-csr", version=1, kind="snn", ids=list(ids),
        offsets=graph.indptr.tolist(), indices=graph.indices.tolist(),
        weights=graph.data.tolist(), pruned_edges=0,
    )))
    result = scratch / "labels.tsv"
    subprocess.run([binary, "cluster", "--input", path, "--out", result,
                    "--resolution", "0.5", "--random-starts", "10", "--seed", "42",
                    "--method", "seurat-louvain"], check=True)
    rows = read_table(result)
    np.testing.assert_array_equal(ids, [x["barcode"] for x in rows])
    mtx = scratch / "graph.mtx"
    mmwrite(str(mtx), graph.astype(float), symmetry="general", precision=17)
    subprocess.run(["Rscript", "--vanilla", Path(__file__).with_suffix(".R"),
                    "--cluster", mtx], check=True)
    return [r["cluster"] for r in rows], Path(str(mtx) + ".labels").read_text().splitlines()


def compare(ref, root):
    a = ad.read_h5ad(root / "analysis.h5ad")
    cells = (ref / "cells.txt").read_text().splitlines()
    genes = (ref / "genes.txt").read_text().splitlines()
    np.testing.assert_array_equal(a.obs_names, cells)
    np.testing.assert_array_equal(a.var_names, genes)
    assert a.shape == (2638, 13714)
    counts = read_sparse(ref, "counts", a.shape)
    assert (a.layers["counts"] != counts).nnz == 0, "retained counts differ"
    normalized = read_sparse(ref, "normalized", a.shape)
    err = abs(normalized - a.X).max()
    assert err < 1e-5
    groups = read_table(ref / "clusters.tsv")
    np.testing.assert_array_equal([x["barcode"] for x in groups], cells)
    mt = np.array([float(x["mt_fraction"]) for x in groups])
    mt_error = np.max(np.abs(a.obs["pct_mt"].to_numpy() - mt))
    assert mt_error < 1e-7
    hvg = (ref / "hvg.txt").read_text().splitlines()
    assert len(set(hvg)) == len(hvg) == 2000 and a.var.highly_variable.sum() == 2000
    selected = set(a.var_names[a.var.highly_variable])
    hvf = read_table(ref / "hvf.tsv")
    np.testing.assert_array_equal([v[""] for v in hvf], genes)
    vst = np.array([float(v["variance.standardized"]) for v in hvf])
    common = [g for g in hvg if g in selected]
    idx = a.var_names.get_indexer(common)
    scaled = np.fromfile(ref / "scaled.f64", dtype="<f8").reshape(len(cells), len(hvg))
    native_transform = a.X[:, idx].toarray().astype(float)
    native_transform -= a.var.scale_mean.to_numpy()[idx]
    native_transform /= a.var.scale_sd.to_numpy()[idx]
    np.minimum(native_transform, 10.0, out=native_transform)
    scaling_error = np.max(np.abs(scaled[:, [hvg.index(g) for g in common]] - native_transform))
    assert scaling_error < 1e-4
    pcs = read_table(ref / "pca.tsv")
    np.testing.assert_array_equal([p["id"] for p in pcs], cells)
    x = np.array([[float(p[f"PC_{k}"]) for k in range(1, 11)] for p in pcs])
    scores = a.obsm["X_pca"][:, :10].astype(float)
    angles = linalg.subspace_angles(x, scores)
    knn = read_sparse(ref, "knn", (len(cells), len(cells)))
    observed = a.obsp["distances"].copy()
    observed.data[:] = 1
    assert np.all(np.diff(observed.indptr) == 20) and np.all(np.diff(knn.indptr) == 20)
    recall = observed.multiply(knn).nnz / knn.nnz
    snn = read_sparse(ref, "snn", knn.shape)
    native = a.obsp["snn"]
    reference_labels = np.array([x["cluster"] for x in groups])
    labels = a.obs.louvain.astype(str).to_numpy()
    layout = read_table(ref / "seurat_layout.tsv")
    np.testing.assert_array_equal([x["barcode"] for x in layout], cells)
    umap = np.array([[float(v) for v in list(row.values())[2:]] for row in layout])
    cross = contingency_matrix(reference_labels, labels)
    match = dict(zip(*linear_sum_assignment(-cross)))
    markers = read_table(ref / "seurat_markers.tsv")
    raw = top_markers(markers, "gene")
    ordered = sorted(markers, key=lambda m: float(m["log_p_no_continuity"]))
    expected = top_markers(ordered, "gene")
    actual = top_markers(read_table(root / "markers/markers.tsv"), "gene_id")
    overlaps, raw_overlaps = [], []
    for i, key in enumerate(np.unique(reference_labels)):
        hits = actual[np.unique(labels)[match[i]]] if i in match else []
        raw_overlaps.append(len(set(raw[key]) & set(hits)) / 20)
        overlaps.append(len(set(expected[key]) & set(hits)) / 20)
    report = dict(
        reference="Seurat 6.0.1", cells=len(cells), genes=len(genes),
        retained_nonzeros=int(counts.nnz), counts_and_order_equal=True,
        mt_max_error=float(mt_error), normalization_max_error=float(err),
        common_hvg=len(common), vst_max_error=float(np.max(abs(a.var.variances_norm.to_numpy() - vst))),
        scaling_max_error=float(scaling_error), pca_max_angle_deg=float(np.degrees(angles).max()),
        pca_subspace_overlap=float(np.mean(np.cos(angles)**2)), knn_recall20=recall,
        snn_edge_jaccard=native.multiply(snn).nnz / (native+snn).nnz,
        native_clusters=len(np.unique(labels)), seurat_clusters=len(np.unique(reference_labels)),
        ari=adjusted_rand_score(reference_labels, labels),
        nmi=normalized_mutual_info_score(reference_labels, labels),
        contingency=cross.tolist(), unmatched_cells=int(len(cells)-sum(cross[i,j] for i,j in match.items())),
        native_trust15=trustworthiness(scores, a.obsm["X_umap"], n_neighbors=15, metric="cosine"),
        seurat_trust15=trustworthiness(x, umap, n_neighbors=15, metric="cosine"),
        raw_zero_p_values=sum(float(m["p_val"]) == 0 for m in markers),
        raw_p_then_fc_mean_top20_overlap=float(np.mean(raw_overlaps)),
        raw_p_then_fc_overlaps=raw_overlaps,
        marker_ranking="Two-sided log Wilcoxon p, tie corrected, no continuity correction",
        mean_top20_overlap=float(np.mean(overlaps)), overlaps=overlaps,
    )
    for name, graph in [("seurat", snn), ("native", native)]:
        with tempfile.TemporaryDirectory() as tmp:
            rust, r = cross_cluster(graph, cells, Path(tmp),
                                    os.getenv("KIRA_SCG_BIN", "target/release/kira-scg"))
        report[f"same_{name}_graph_ari"] = adjusted_rand_score(rust, r)
        if name == "native":
            report["native_roundtrip_ari"] = adjusted_rand_score(rust, labels)
    text = json.dumps(report, indent=2, allow_nan=False)
    (root / "seurat-comparison.json").write_text(text + "\n")
    print(text)
    assert min(report["same_native_graph_ari"], report["same_seurat_graph_ari"],
               report["native_roundtrip_ari"]) == 1.0
    assert len(common) >= 1980 and report["ari"] >= 0.90 and report["mean_top20_overlap"] >= 0.80


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
