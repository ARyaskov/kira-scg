"""Independent PBMC3k pipeline with Scanpy VST, LAPACK, SciPy and NetworkX."""
import argparse
import csv
import json
import os
import tempfile
from pathlib import Path

from analysis_reference import independent_counts
import anndata as ad
import networkx as nx
import numpy as np
import scanpy as sc
from scipy import linalg, sparse, stats
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def partition(counts):
    data = ad.AnnData(counts.copy())
    sc.pp.highly_variable_genes(data, flavor="seurat_v3", n_top_genes=2000)
    sc.pp.normalize_total(data, target_sum=10000)
    sc.pp.log1p(data)
    x = data.X[:, data.var.highly_variable.to_numpy()].toarray()
    x -= x.mean(axis=0)
    x /= x.std(axis=0, ddof=1)
    np.minimum(x, 10, out=x)
    u, sigma, _ = linalg.svd(x, full_matrices=False)
    scores = u[:, :10] * sigma[:10]
    dist = cdist(scores, scores)
    nearest = np.argsort(dist, axis=1, kind="stable")[:, :20]
    size = len(nearest)
    incidence = sparse.csr_matrix((np.ones(size*20), nearest.ravel(),
                                   np.arange(0, size*20+1, 20)), shape=(size, size))
    snn = incidence @ incidence.T
    snn.data /= 40 - snn.data
    snn.data[snn.data < 1/15] = 0
    snn.eliminate_zeros()
    snn.setdiag(0.5)
    runs, best = optimize(snn)
    return runs[best][1], data.X, runs, best, snn


def optimize(snn):
    size = snn.shape[0]
    graph = nx.from_scipy_sparse_array(snn)
    # Match the ten starts on the Rust side. Select exclusively by the
    # objective before reading any observed labels. Keep the first start
    # and per-seed diagnostics to make optimizer sensitivity visible.
    runs = []
    for seed in range(42, 52):
        communities = nx.community.louvain_communities(graph, seed=seed, resolution=0.5)
        groups = np.empty(size, dtype=int)
        for number, members in enumerate(communities):
            groups[list(members)] = number
        runs.append((nx.community.modularity(graph, communities, resolution=0.5), groups))
    best = max(range(len(runs)), key=lambda i: runs[i][0])
    return runs, best


def markers(x, groups, genes):
    # Rank once per gene. Use pooled tie counts for the asymptotic variance.
    sizes = np.bincount(groups)
    n = len(groups)
    mask = (np.arange(len(sizes))[:, None] == groups).astype(float)
    results = []
    x = x.tocsc()
    for start in range(0, len(genes), 128):
        y = x[:, start:start+128].toarray()
        ranks = stats.rankdata(y, axis=0, method="average")
        ties = np.apply_along_axis(stats.tiecorrect, 0, ranks)
        linear = np.expm1(y)
        total = linear.sum(axis=0)
        sums = mask @ linear
        hits = mask @ (y > 0).astype(float)
        detected = (y > 0).sum(axis=0)
        a = sizes[:, None]
        b = n - a
        fc = np.log2((sums + 1) / a) - np.log2((total - sums + 1) / b)
        keep = (fc >= 0.25) & (np.maximum(hits / a, (detected - hits) / b) >= 0.1)
        variance = a * b * (n + 1) * ties / 12
        z = np.abs(mask @ ranks - a * (n + 1) / 2) / np.sqrt(np.where(variance > 0, variance, 1))
        results.append(np.where(keep & (variance > 0), z, -np.inf))
    return [set(genes[np.argsort(-z, kind="stable")[:20]]) for z in np.hstack(results)]


def compare(mex, root, cross_graph=False):
    counts, genes, cells, _ = independent_counts(mex)
    reference, norm, runs, best, snn = partition(counts)
    expected = markers(norm, reference, genes)
    with (root / "clustering/clusters.tsv").open() as file:
        rows = list(csv.reader(file, delimiter="\t"))[1:]
    np.testing.assert_array_equal(cells, [row[0] for row in rows])
    labels = np.array([int(row[1]) for row in rows])
    cross = np.zeros((len(expected), labels.max()+1), dtype=int)
    np.add.at(cross, (reference, labels), 1)
    match = dict(zip(*linear_sum_assignment(-cross)))
    observed = [set() for _ in range(cross.shape[1])]
    with (root / "markers/markers.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            observed[int(row["cluster"])].add(row["gene_id"])
    overlap = [len(group & observed[match[i]])/20 if i in match else 0
               for i, group in enumerate(expected)]
    report = dict(best_reference_seed=42+best,
                  by_seed=[dict(seed=i+42, modularity=q, ari=adjusted_rand_score(labels, g),
                                clusters=len(np.unique(g))) for i, (q, g) in enumerate(runs)],
                  ari=adjusted_rand_score(labels, reference),
                  nmi=normalized_mutual_info_score(labels, reference),
                  reference_sizes=np.bincount(reference).tolist(),
                  overlap_by_reference_cluster=overlap, mean_top20_overlap=float(np.mean(overlap)),
                  contingency=cross.tolist())
    # Compare independent references after selecting the highest modularity.
    layout = root / "seurat_layout.tsv"
    if layout.exists():
        with layout.open() as file:
            rows = list(csv.DictReader(file, delimiter="\t"))
        np.testing.assert_array_equal(cells, [row["barcode"] for row in rows])
        seurat = np.array([row["cluster"] for row in rows])
        report["reference_vs_seurat_ari"] = adjusted_rand_score(reference, seurat)
        report["native_vs_seurat_ari"] = adjusted_rand_score(labels, seurat)
        for entry, (_, g) in zip(report["by_seed"], runs):
            entry["ari_vs_seurat"] = adjusted_rand_score(g, seurat)
    if cross_graph:
        # Isolate the effect of changing the optimizer and diagonal convention
        # on the independent Python graph. Leave the original gate intact.
        from analysis_seurat import cross_cluster
        shared = snn.copy()
        shared.setdiag(0)
        shared.eliminate_zeros()
        with tempfile.TemporaryDirectory() as tmp:
            rust, r = cross_cluster(shared, cells, Path(tmp),
                                    os.getenv("KIRA_SCG_BIN", "target/release/kira-scg"))
        alternate, index = optimize(shared)
        nx_labels = alternate[index][1]
        report["python_graph"] = dict(
            rust_vs_r=adjusted_rand_score(rust, r),
            networkx_without_loops_vs_native=adjusted_rand_score(nx_labels, labels),
            networkx_without_loops_vs_original=adjusted_rand_score(nx_labels, reference),
            networkx_without_loops_vs_r=adjusted_rand_score(nx_labels, r),
            networkx_without_loops_clusters=len(np.unique(nx_labels)),
            original_networkx_vs_r=adjusted_rand_score(reference, r),
            r_clusters=len(np.unique(r)),
            native_end_to_end_vs_r=adjusted_rand_score(labels, r),
        )
        if layout.exists():
            report["python_graph"]["networkx_without_loops_vs_seurat"] = adjusted_rand_score(
                nx_labels, seurat
            )
        assert report["python_graph"]["rust_vs_r"] == 1.0
    text = json.dumps(report, indent=2)
    print(text)
    (root / "end-to-end.json").write_text(text+"\n")
    assert report["ari"] >= 0.90 and report["mean_top20_overlap"] >= 0.80, report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mex", type=Path)
    parser.add_argument("root", type=Path)
    parser.add_argument("--cross-graph", action="store_true")
    compare(**vars(parser.parse_args()))
