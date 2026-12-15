"""Check the native PBMC3k output with direct numerical references."""

import argparse
from array import array
from collections import Counter
import csv
import hashlib
import heapq
import itertools
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile


def read(h5, path, code):
    if path.endswith("/indptr"):
        info = subprocess.check_output(["h5dump", "-H", "-d", path, str(h5)], text=True)
        code = "i" if "H5T_STD_I32" in info else "q"
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "values.bin"
        subprocess.run(["h5dump", "--binary=LE", f"--output={binary}", "-d", path, str(h5)],
                       check=True, stdout=subprocess.DEVNULL)
        numbers = array(code)
        numbers.frombytes(binary.read_bytes())
        if sys.byteorder == "big":
            numbers.byteswap()
        return numbers

def csr(h5, path, code):
    idx = read(h5, path + "/indices", "i")
    data = read(h5, path + "/data", code)
    ptr = read(h5, path + "/indptr", "q")
    return [dict(zip(idx[a:b], data[a:b])) for a, b in zip(ptr[:-1], ptr[1:])]


def check_matrix(mex, output):
    h5 = output / "analysis.h5ad"
    genes = [tuple(line.split("\t")) for line in (mex / "genes.tsv").read_text().splitlines()]
    barcodes = (mex / "barcodes.tsv").read_text().splitlines()
    def entries():
        with (mex / "matrix.mtx").open() as fp:
            for line in itertools.islice(fp, 3, None):
                gene, cell, count = map(int, line.split())
                yield gene - 1, cell - 1, count

    detected = [0] * len(barcodes)
    for gene, cell, count in entries():
        assert count > 0
        detected[cell] += 1
    expressing = [0] * len(genes)
    for gene, cell, count in entries():
        if detected[cell] >= 200:
            expressing[gene] += 1
    feature_ix = [i for i, n in enumerate(expressing) if n >= 3]
    feature_map = {g: i for i, g in enumerate(feature_ix)}
    expected = [list() for _ in barcodes]
    for gene, cell, count in entries():
        if gene in feature_map:
            expected[cell].append((feature_map[gene], count))
    cells = []
    for cell, entries in enumerate(expected):
        n = len(entries)
        total = sum(value for _, value in entries)
        mito = sum(value for g, value in entries if genes[feature_ix[g]][1].startswith("MT-"))
        if detected[cell] >= 200 and 200 < n < 2500 and mito * 20 < total:
            cells.append((cell, total, mito / total))
    genes_tsv = list(csv.DictReader((output / "hvg/genes.tsv").open(), delimiter="\t"))
    cells_tsv = list(csv.DictReader((output / "qc/cells.tsv").open(), delimiter="\t"))
    assert [row["gene_id"] for row in genes_tsv] == [genes[i][0] for i in feature_ix]
    assert [row["barcode"] for row in cells_tsv] == [barcodes[i] for i, _, _ in cells]
    x_values = read(h5, "/X/data", "f")
    x_indices = read(h5, "/X/indices", "i")
    x_ptr = read(h5, "/X/indptr", "q")
    dtype = subprocess.check_output(["h5dump", "-H", "-d", "/layers/counts/data", str(h5)], text=True)
    counts_code = "Q" if "H5T_STD_U64LE" in dtype else "f"
    count_values = read(h5, "/layers/counts/data", counts_code)
    assert read(h5, "/layers/counts/indices", "i") == x_indices
    assert read(h5, "/layers/counts/indptr", "q") == x_ptr
    mt_max = normalized_max = normalized_sum = 0.0
    for i, (cell, total, mt) in enumerate(cells):
        row = cells_tsv[i]
        assert float(row["counts"]) == total
        assert int(row["detected"]) == len(expected[cell])
        mt_max = max(mt_max, abs(float(row["mt_fraction"]) - mt))
        start, stop = x_ptr[i:i+2]
        expected_row = sorted(expected[cell])
        assert list(zip(x_indices[start:stop], count_values[start:stop])) == expected_row
        for stored, (_, expected_count) in zip(x_values[start:stop], expected_row):
            error = abs(stored - math.log1p(expected_count * 1e4 / total))
            normalized_max = max(normalized_max, error)
            normalized_sum += error

    assert mt_max < 1e-7 and normalized_max < 1e-5
    return {
        "reference": "Python standard library and h5dump independent Matrix Market parser",
        "original_cells": len(barcodes),
        "retained_cells": len(cells),
        "retained_features": len(feature_ix),
        "retained_nonzero_counts": len(count_values),
        "cell_and_feature_order_equal": True,
        "counts_equal": True,
        "retained_counts_dtype": "uint64" if counts_code == "Q" else "float32",
        "mt_fraction_max_abs_error": mt_max,
        "normalization_max_abs_error": normalized_max,
        "normalization_mean_abs_error": normalized_sum / (len(cells) * len(feature_ix)),
    }


def check_graphs(h5):
    knn = csr(h5, "/obsp/distances", "d")
    snn = csr(h5, "/obsp/snn", "f")
    fuzzy_graph = csr(h5, "/obsp/connectivities", "f")
    pca = read(h5, "/obsm/X_pca", "f")
    embedding = read(h5, "/obsm/X_umap", "f")
    n, k = len(knn), len(knn[0])
    width = len(pca) // n
    scores = [list(pca[i * width:i * width + 10]) for i in range(n)]
    layout = [embedding[2 * i:2 * i + 2] for i in range(n)]

    max_error = 0.0
    exact_memberships = 0
    in_tolerance = 0
    for i, score in enumerate(scores):
        distances = [math.dist(score, other) for other in scores]
        expected = heapq.nsmallest(k, range(n), key=lambda j: (distances[j], j))
        exact_memberships += set(expected) == knn[i].keys()
        kth = distances[expected[-1]]
        in_tolerance += sum(distances[j] <= kth + 1e-9 for j in knn[i])
        max_error = max(max_error, max(abs(distances[j] - d) for j, d in knn[i].items()))

    inverted = [[] for _ in range(n)]
    for i, row in enumerate(knn):
        for neighbor in row:
            inverted[neighbor].append(i)
    snn_error = 0.0
    for i, row in enumerate(knn):
        shared = Counter(other for j in row for other in inverted[j])
        expected = {j: s / (2 * k - s) for j, s in shared.items() if s / (2 * k - s) >= 1 / 15}
        assert expected.keys() == snn[i].keys()
        snn_error = max(snn_error, max(abs(expected[j] - d) for j, d in snn[i].items()))

    # Use the standard-library implementation when available, including
    # the scalar fallback on Python versions before 3.12.
    inner_product = getattr(math, "sumprod", lambda a, b: math.fsum(x * y for x, y in zip(a, b)))
    normalized = []
    for row in scores:
        norm = math.hypot(*row)
        normalized.append([value / norm for value in row])
    directed = []
    trust_sum = continuity_sum = 0
    for i, row in enumerate(normalized):
        distances = [max(0.0, 1.0 - inner_product(row, other)) for other in normalized]
        distances[i] = math.inf
        nearest = sorted(range(n), key=distances.__getitem__)[:29]
        cut = [distances[j] for j in nearest]
        rho = next((d for d in cut if d > 0), 0.0)
        target = math.log2(30)
        lo, hi = 0.0, max(cut)
        def membership(sigma):
            return [math.exp(-max(0.0, distance - rho) / sigma) for distance in cut]
        while sum(membership(hi)) < target:
            hi *= 2
        for _ in range(64):
            mid = (lo + hi) / 2
            if sum(membership(mid)) < target:
                lo = mid
            else:
                hi = mid
        sigma = max(hi, 0.001 * sum(cut) / 30)
        directed.append(dict(zip(nearest, membership(sigma))))

        high_order = sorted(range(n), key=distances.__getitem__)
        projected = [math.dist(layout[i], other) for other in layout]
        projected[i] = math.inf
        low_order = sorted(range(n), key=projected.__getitem__)
        high_top = set(high_order[:15])
        low_top = set(low_order[:15])
        trust_sum += sum(high_order.index(j) + 1 - 15 for j in low_top - high_top)
        continuity_sum += sum(low_order.index(j) + 1 - 15 for j in high_top - low_top)

    symmetric = [dict(row) for row in directed]
    for i, row in enumerate(directed):
        for j, p in row.items():
            q = directed[j].get(i, 0)
            symmetric[i][j] = symmetric[j][i] = p + q - p * q
    error = intersection = union = 0
    unmatched_max = 0.0
    for expect, observed in zip(symmetric, fuzzy_graph):
        union += len(expect.keys() | observed.keys())
        intersection += len(expect.keys() & observed.keys())
        error = max(error, max(abs(expect.get(k, 0.0) - observed.get(k, 0.0))
                               for k in expect.keys() | observed.keys()))
        unmatched_max = max(unmatched_max, max(
            (max(expect.get(k, 0.0), observed.get(k, 0.0)) for k in expect.keys() ^ observed.keys()),
            default=0.0,
        ))
    coefficient = 2 / (n * 15 * (2 * n - 3 * 15 - 1))
    assert in_tolerance == n * k and max_error < 1e-5
    assert snn_error < 1e-7 and error < 1e-3
    return {
        "reference": "Python standard library direct pairwise coordinates and neighborhood incidence formulas",
        "knn_tie_aware_recall": in_tolerance / (n * k),
        "knn_exact_row_membership": exact_memberships / n,
        "knn_distance_max_abs_error": max_error,
        "snn_entries": sum(map(len, snn)),
        "snn_edge_sets_exact": True,
        "snn_weight_max_abs_error": snn_error,
        "umap_fuzzy_jaccard": intersection / union,
        "umap_fuzzy_max_abs_error": error,
        "umap_max_unmatched_weight": unmatched_max,
        "umap_trustworthiness_15": 1 - coefficient * trust_sum,
        "umap_continuity_15": 1 - coefficient * continuity_sum,
    }


def check_markers(output, fp, np):
    features = fp["var/_index"].asstr()[:]
    label_codes = fp["obs/louvain/codes"][:]
    labels = fp["obs/louvain/categories"].asstr()[:][label_codes]
    assert np.all(label_codes >= 0)
    with (output / "markers/markers.tsv").open() as file:
        markers = list(csv.DictReader(file, delimiter="\t"))
    ids = {feature: i for i, feature in enumerate(features)}
    select = {ids[marker["gene_id"]] for marker in markers}
    raw_to_selected = np.full(len(features), -1, dtype=np.int64)
    raw_to_selected[list(sorted(select))] = np.arange(len(select))
    columns = raw_to_selected[fp["X/indices"][:]]
    offsets = fp["X/indptr"][:]
    values = fp["X/data"][:]
    expression = np.zeros((len(labels), len(select)), dtype=np.float64)
    for row, (start, end) in enumerate(zip(offsets[:-1], offsets[1:])):
        mapped = columns[start:end]
        include = mapped >= 0
        expression[row, mapped[include]] = values[start:end][include]

    fc_error = detected_error = auc_error = log_p_error = log_adjusted_error = 0.0
    tested_p = 0
    for marker in markers:
        gene = expression[:, raw_to_selected[ids[marker["gene_id"]]]]
        member = labels == marker["cluster"]
        n = len(member)
        n1 = int(member.sum())
        n2 = n - n1
        assert n1 > 0 and n2 > 0
        target = gene[member]
        other = gene[~member]
        fold_change = math.log2((np.expm1(target).sum() + 1.0) / n1)
        fold_change -= math.log2((np.expm1(other).sum() + 1.0) / n2)
        fc_error = max(fc_error, abs(fold_change - float(marker["avg_log2FC"])))
        detected_error = max(
            detected_error, abs(np.mean(target > 0) - float(marker["pct.1"])),
            abs(np.mean(other > 0) - float(marker["pct.2"])),
        )

        _, inverse, counts = np.unique(gene, return_inverse=True, return_counts=True)
        midranks = np.cumsum(counts) - (counts - 1.0) / 2.0
        u = midranks[inverse[member]].sum() - n1 * (n1 + 1.0) / 2.0
        pairs = n1 * n2
        auc_error = max(auc_error, abs(u / pairs - float(marker["auroc"])))
        ties = sum(int(count) ** 3 - int(count) for count in counts)
        variance = pairs * (n + 1.0 - ties / (n * (n - 1.0))) / 12.0
        z = abs(u - pairs / 2.0) / math.sqrt(variance)
        p = math.erfc(z / math.sqrt(2.0))
        observed_p = float(marker["p_val"])
        if p > 1e-300 and observed_p > 1e-300:
            assert int(marker["family_size"]) == len(features)
            expected_adjusted = min(1.0, p * len(features))
            log_p_error = max(log_p_error, abs(math.log(p) - math.log(observed_p)))
            log_adjusted_error = max(
                log_adjusted_error, abs(math.log(expected_adjusted) - math.log(float(marker["p_val_adj"])))
            )
            tested_p += 1
    assert markers and tested_p > 0
    assert fc_error < 1e-6 and detected_error < 1e-12 and auc_error < 1e-12
    assert log_p_error < 1e-8 and log_adjusted_error < 1e-8
    return {
        "marker_rows": len(markers),
        "checked_non_underflow_pvalue_rows": tested_p,
        "log2_fold_change_max_abs_error": fc_error,
        "detected_fraction_max_abs_error": detected_error,
        "auroc_max_abs_error": auc_error,
        "natural_log_p_max_abs_error": log_p_error,
        "natural_log_adjusted_p_max_abs_error": log_adjusted_error,
    }


def check_numpy(output, markers_only=False):
    import h5py
    import networkx as nx
    import numpy as np

    report = {"numpy": np.__version__, "h5py": h5py.__version__, "networkx": nx.__version__}
    with h5py.File(output / "analysis.h5ad", "r") as fp:
        report["markers"] = check_markers(output, fp, np)
        if not markers_only:
            check_scaling_pca(fp, report, np)
            check_louvain(fp, report, np, nx, output)
    return report


def check_scaling_pca(fp, report, np):
    hvg = np.asarray(fp["var/highly_variable"], dtype=bool)
    indptr = np.asarray(fp["layers/counts/indptr"])
    cols = np.asarray(fp["layers/counts/indices"])
    counts = np.asarray(fp["layers/counts/data"], dtype=np.float64)
    features = np.repeat(-1, len(hvg))
    features[hvg] = np.arange(hvg.sum())
    ncells = len(indptr) - 1
    scaled = np.zeros((ncells, hvg.sum()), dtype=np.float64)
    for i, (start, end) in enumerate(zip(indptr[:-1], indptr[1:])):
        values = counts[start:end]
        retained = features[cols[start:end]]
        keep = retained >= 0
        scaled[i, retained[keep]] = np.log1p(10000.0 * values[keep] / values.sum())
    mean = scaled.mean(axis=0)
    sd = scaled.std(axis=0, ddof=1)
    report["mean_max_error"] = float(np.max(np.abs(mean - fp["var/scale_mean"][:][hvg])))
    report["sd_max_error"] = float(np.max(np.abs(sd - fp["var/scale_sd"][:][hvg])))
    scaled -= mean
    scaled /= np.where(sd > 0, sd, 1.0)
    np.minimum(scaled, 10.0, out=scaled)
    scores = np.asarray(fp["obsm/X_pca"], dtype=np.float64)
    loadings = np.asarray(fp["varm/PCs"], dtype=np.float64)[hvg]
    sigma = np.sqrt(np.asarray(fp["uns/pca/variance"], dtype=np.float64) * (ncells - 1))
    ref_u, ref_s, ref_vt = np.linalg.svd(scaled, full_matrices=False)
    overlap = np.linalg.svd(ref_vt[:10] @ loadings[:, :10], compute_uv=False)
    angles = np.arccos(np.clip(overlap, 0.0, 1.0))
    relative_error = np.abs(sigma - ref_s[:len(sigma)]) / ref_s[:len(sigma)]
    report["pca_orthogonality_max_error"] = float(np.max(np.abs(loadings.T @ loadings - np.eye(len(sigma)))))
    report["pca_top10_subspace_overlap"] = float(np.mean(overlap ** 2))
    report["pca_top10_max_angle_degrees"] = float(np.degrees(angles).max())
    report["pca_top10_relative_singular_error"] = float(relative_error[:10].max())
    report["pca_max_relative_singular_error"] = float(relative_error.max())
    report["pca_relative_frobenius_error"] = float(np.linalg.norm(scaled - scores @ loadings.T) / np.linalg.norm(scaled))
    assert report["mean_max_error"] < 1e-6 and report["sd_max_error"] < 1e-6
    assert report["pca_top10_relative_singular_error"] < 0.15
    report["pca_exact_rank50_relative_error"] = float(np.linalg.norm(ref_s[len(sigma):]) / np.linalg.norm(ref_s))


def check_louvain(fp, report, np, nx, output):
    method = json.loads((output / "config.json").read_text())["clustering"]["method"]
    ncells = len(fp["obs/louvain/codes"])
    csr = fp["obsp/snn"]
    graph = nx.Graph()
    graph.add_nodes_from(range(ncells))
    for i, (start, end) in enumerate(zip(csr["indptr"][:-1], csr["indptr"][1:])):
        for j, weight in zip(csr["indices"][start:end], csr["data"][start:end]):
            if j > i or (j == i and method != "seurat-louvain"):
                graph.add_edge(i, int(j), weight=float(weight) * (0.5 if i == j else 1.0))
    rust = fp["obs/louvain/codes"][:]
    rust_communities = [set(np.flatnonzero(rust == label)) for label in np.unique(rust)]
    reference = nx.community.louvain_communities(graph, resolution=0.5, seed=42)
    ref = np.empty(ncells, dtype=np.int64)
    for label, community in enumerate(reference):
        ref[list(community)] = label
    confusion = np.zeros((len(rust_communities), len(reference)), dtype=np.int64)
    np.add.at(confusion, (rust, ref), 1)
    def choose_two(values):
        return np.sum(values * (values - 1) / 2)
    common = choose_two(confusion)
    rust_pairs = choose_two(confusion.sum(axis=1))
    ref_pairs = choose_two(confusion.sum(axis=0))
    expect = rust_pairs * ref_pairs / (ncells * (ncells - 1) / 2)
    report["louvain_ari"] = float((common - expect) / ((rust_pairs + ref_pairs) / 2 - expect))
    report["louvain_rust_clusters"] = sorted(map(len, rust_communities), reverse=True)
    report["louvain_reference_clusters"] = sorted(map(len, reference), reverse=True)
    report["louvain_rust_modularity"] = nx.community.modularity(graph, rust_communities, resolution=0.5)
    report["louvain_reference_modularity"] = nx.community.modularity(graph, reference, resolution=0.5)


def read_coordinates(path, dimensions, np):
    with path.open() as file:
        rows = list(csv.reader(file, delimiter="\t"))[1:]
    ids = [row[0] for row in rows]
    coords = np.array([row[1:dimensions + 1] for row in rows], dtype=np.float64)
    return ids, coords


def trustworthiness(source, embedding, np, k=15):
    n = len(source)
    penalty = 0
    for i, row in enumerate(source):
        distances = np.sum((source - row) ** 2, axis=1)
        layout_distances = np.sum((embedding - embedding[i]) ** 2, axis=1)
        distances[i] = np.inf
        layout_distances[i] = np.inf
        rank = np.argsort(distances, kind="stable")
        inverse = np.empty(n, dtype=np.int64)
        inverse[rank] = np.arange(n)
        projected = np.argsort(layout_distances, kind="stable")[:k]
        penalty += np.maximum(0, inverse[projected] + 1 - k).sum()
    return float(1 - 2.0 * penalty / (n * k * (2 * n - 3 * k - 1)))


def check_tsne(runs):
    import numpy as np

    timings = {}
    for directory, log_path in runs:
        run = Path(directory)
        config = json.loads((run / "config.json").read_text())
        method = config["tsne"]["method"]
        summary = json.loads((run / "summary.json").read_text())
        log = Path(log_path).read_text()
        rss = re.search(r"(\d+)\s+maximum resident set size", log)
        wall = re.search(r"(\d+(?:\.\d+)?)\s+real", log)
        columns = config["neighbors"]["dimensions"]
        width = max(columns) + 1 if columns else config["components"]
        reference_ids, source = read_coordinates(run / "pca/embeddings.tsv", width, np)
        if columns:
            source = source[:, columns]
        layout = run / "embedding/tsne.tsv"
        ids, coords = read_coordinates(layout, config["tsne"]["n_components"], np)
        assert ids == reference_ids
        assert np.all(np.isfinite(coords))
        timings.setdefault(method, []).append({
            "tsne_s": summary["seconds"]["tsne"],
            "wall_s": float(wall[1]) if wall else None,
            "rss_bytes": int(rss[1]) if rss else None,
            "trustworthiness_at_15": trustworthiness(source, coords, np),
            "tsv_sha256": hashlib.sha256(layout.read_bytes()).hexdigest(),
        })

    return {
        method: {
            "runs": rows,
            "tsne_median_s": statistics.median(row["tsne_s"] for row in rows),
            "byte_identical_repeats": len({row["tsv_sha256"] for row in rows}) == 1 if len(rows) > 1 else None,
        }
        for method, rows in timings.items()
    }


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("mex_dir", type=Path)
    args.add_argument("result_dir", type=Path)
    args.add_argument("--skip-scalar", action="store_true", help="skip Python and h5dump comparisons")
    numerical = args.add_mutually_exclusive_group()
    numerical.add_argument("--numpy", action="store_true", help="check scaling, PCA, Louvain and markers")
    numerical.add_argument("--markers-only", action="store_true", help="only run the NumPy marker check")
    args.add_argument("--timed-tsne", action="append", nargs=2, metavar=("RESULT_DIR", "TIME_LOG"),
                      help="report one existing /usr/bin/time -l run; may be repeated")
    settings = args.parse_args()
    report = {}
    if not settings.skip_scalar and not settings.markers_only:
        report["preprocessing"] = check_matrix(settings.mex_dir, settings.result_dir)
        report["graphs"] = check_graphs(settings.result_dir / "analysis.h5ad")
    if settings.numpy or settings.markers_only:
        report["numpy_reference"] = check_numpy(settings.result_dir, settings.markers_only)
    if settings.timed_tsne:
        report["tsne"] = check_tsne(settings.timed_tsne)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
