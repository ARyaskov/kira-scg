"""Independent PBMC3k QC, PCA, graph, and embedding checks through H5AD."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path

import anndata as ad
import networkx as nx
import numpy as np
import scanpy as sc
from scipy import linalg, sparse, stats
from scipy.io import mmread
from scipy.spatial.distance import cdist
from sklearn.manifold import trustworthiness
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def maximum_delta(left, right):
    delta = left - right
    values = delta.data if sparse.issparse(delta) else np.asarray(delta)
    return float(np.max(np.abs(values), initial=0.0))


def independent_counts(mex):
    genes = np.loadtxt(mex / "genes.tsv", dtype=str, delimiter="\t")
    barcodes = np.loadtxt(mex / "barcodes.tsv", dtype=str)
    counts = mmread(mex / "matrix.mtx", spmatrix=True).tocsr().T.tocsr()
    counts.sum_duplicates()
    counts.eliminate_zeros()
    assert counts.shape == (2700, 32738)
    initial_cells = counts.getnnz(axis=1) >= 200
    initial_features = counts[initial_cells].getnnz(axis=0) >= 3
    counts = counts[initial_cells][:, initial_features].tocsr()
    genes = genes[initial_features]
    totals = np.asarray(counts.sum(axis=1)).ravel()
    mito = np.char.startswith(genes[:, 1], "MT-")
    mt_counts = np.asarray(counts[:, mito].sum(axis=1)).ravel()
    mt_fraction = np.divide(mt_counts, totals, out=np.full(totals.shape, np.nan), where=totals > 0)
    detected = counts.getnnz(axis=1)
    retain = (detected > 200) & (detected < 2500) & (mt_fraction < 0.05)
    return counts[retain], genes[:, 0], barcodes[initial_cells][retain], mt_fraction[retain]


def qc_normalization_hvg(analysis, mex, report):
    counts, genes, cells, mt_fraction = independent_counts(mex)
    np.testing.assert_array_equal(analysis.obs_names, cells)
    np.testing.assert_array_equal(analysis.var_names, genes)
    assert sparse.issparse(analysis.X) and sparse.issparse(analysis.layers["counts"])
    assert maximum_delta(analysis.layers["counts"], counts) == 0
    np.testing.assert_array_equal(analysis.obs["n_genes"], counts.getnnz(axis=1))
    np.testing.assert_array_equal(analysis.obs["n_counts"], np.asarray(counts.sum(axis=1)).ravel())
    mt_error = maximum_delta(analysis.obs["pct_mt"].to_numpy(), mt_fraction)
    assert mt_error < 1e-7, mt_error
    normalized = counts.astype(np.float64)
    normalized.data *= np.repeat(
        10000.0 / np.asarray(counts.sum(axis=1)).ravel(), counts.getnnz(axis=1)
    )
    np.log1p(normalized.data, out=normalized.data)
    norm_delta = analysis.X - normalized
    norm_abs_error = float(np.abs(norm_delta.data).max(initial=0))
    assert norm_abs_error < 1e-5, norm_abs_error
    relative = norm_delta.multiply(normalized.power(-1))
    reference = ad.AnnData(counts)
    sc.pp.highly_variable_genes(reference, flavor="seurat_v3", n_top_genes=2000)
    expected_hvg = reference.var["highly_variable"].to_numpy()
    rust_hvg = analysis.var["highly_variable"].to_numpy()
    shared = int(np.count_nonzero(expected_hvg & rust_hvg))
    correlation = stats.spearmanr(
        analysis.var["variances_norm"], reference.var["variances_norm"]
    ).statistic
    assert rust_hvg.sum() == 2000
    assert shared >= 1980, shared
    report.update(
        original_cells=2700,
        retained_features=int(counts.shape[1]),
        retained_cells=int(counts.shape[0]),
        retained_counts_exact=True,
        retained_counts_dtype=str(analysis.layers["counts"].dtype),
        mt_fraction_max_abs_error=mt_error,
        normalization_max_abs_error=norm_abs_error,
        normalization_max_relative_error=float(np.abs(relative.data).max(initial=0)),
        normalization_mean_abs_error=float(np.abs(norm_delta.data).sum() / np.prod(counts.shape)),
        hvg_overlap=shared,
        hvg_jaccard=shared / int(np.count_nonzero(expected_hvg | rust_hvg)),
        hvg_variance_spearman=float(correlation),
        hvg_variance_max_abs_error=maximum_delta(
            analysis.var["variances_norm"].to_numpy(), reference.var["variances_norm"].to_numpy()
        ),
    )
    return normalized, rust_hvg


def scaling_pca(analysis, normalized, hvg, report):
    scaled = normalized[:, hvg].toarray()
    center = scaled.mean(axis=0)
    sd = scaled.std(axis=0, ddof=1)
    center_error = maximum_delta(analysis.var.loc[hvg, "scale_mean"].to_numpy(), center)
    sd_error = maximum_delta(analysis.var.loc[hvg, "scale_sd"].to_numpy(), sd)
    assert center_error < 1e-6, center_error
    assert sd_error < 1e-6, sd_error
    scaled -= center
    scaled /= np.where(sd > 0, sd, 1)
    np.minimum(scaled, 10.0, out=scaled)
    # The reference uses the same selected genes to isolate PCA from VST
    # membership differences. Truncated randomized SVD accuracy is measured
    # against a full LAPACK decomposition.
    ref_u, ref_s, ref_vt = linalg.svd(scaled, full_matrices=False)
    scores = analysis.obsm["X_pca"].astype(np.float64)
    loadings = analysis.varm["PCs"][hvg].astype(np.float64)
    k = scores.shape[1]
    assert loadings.shape == (hvg.sum(), k) and k >= 10
    assert np.count_nonzero(analysis.varm["PCs"][~hvg]) == 0
    np.testing.assert_allclose(loadings.T @ loadings, np.eye(k), rtol=0, atol=2e-6)
    sigma = np.sqrt(np.array(analysis.uns["pca"]["variance"], dtype=np.float64) * (len(scores) - 1))
    np.testing.assert_allclose(np.linalg.norm(scores, axis=0), sigma, rtol=1e-5)
    projection = scores @ loadings.T
    transformed_norm = np.linalg.norm(scaled)
    singular_error = np.abs(sigma - ref_s[:k]) / ref_s[:k]
    angles = linalg.subspace_angles(ref_vt[:10].T, loadings[:, :10])
    cell_angles = linalg.subspace_angles(ref_u[:, :10], scores[:, :10])
    assert singular_error[:10].max() < 0.15, singular_error[:10]
    report.update(
        scaling_mean_max_abs_error=center_error, scaling_sd_max_abs_error=sd_error,
        scaled_reference_min=float(scaled.min()), scaled_reference_max=float(scaled.max()),
        pca_top10_max_principal_angle_degrees=float(np.degrees(angles).max()),
        pca_top10_max_cell_angle_degrees=float(np.degrees(cell_angles).max()),
        pca_top10_subspace_overlap=float(np.mean(np.cos(angles) ** 2)),
        pca_top10_max_relative_singular_error=float(singular_error[:10].max()),
        pca_max_relative_singular_error=float(singular_error.max()),
        pca_top10_max_explained_variance_abs_error=maximum_delta(
            sigma[:10] ** 2 / (len(scores) - 1), ref_s[:10] ** 2 / (len(scores) - 1)
        ),
        pca_relative_frobenius_error=float(np.linalg.norm(scaled - projection) / transformed_norm),
        pca_exact_rank_k_relative_error=float(np.linalg.norm(ref_s[k:]) / transformed_norm),
    )
    return scores[:, :10]


def knn_snn(analysis, scores, report):
    observed = analysis.obsp["distances"].tocsr()
    n = len(scores)
    truth = cdist(scores, scores, metric="euclidean")
    k = int(np.diff(observed.indptr)[0])
    row_size = np.diff(observed.indptr)
    # Some H5AD exporters omit zero self-distances from sparse storage.
    if not (observed.diagonal() == 0).all() or not np.all(row_size == k):
        raise AssertionError("invalid exported distance row sizes or diagonal")
    include_self = np.array([i in observed.indices[l:r] for i, (l, r) in enumerate(zip(
        observed.indptr[:-1], observed.indptr[1:]
    ))])
    assert np.all(include_self == include_self[0])
    if not include_self[0]:
        k += 1
    assert k == 20
    kth_distance = np.partition(truth, k - 1, axis=1)[:, k - 1]
    rows = np.repeat(np.arange(n), row_size)
    value_error = maximum_delta(observed.data, truth[rows, observed.indices])
    assert value_error < 1e-5, value_error
    ties = observed.data <= kth_distance[rows] + 1e-6
    assert ties.all(), f"{np.count_nonzero(~ties)} neighbor entries outside tie tolerance"

    incidence = observed.copy()
    incidence.data = np.ones_like(incidence.data, dtype=np.float64)
    incidence.setdiag(1.0)
    incidence.eliminate_zeros()
    shared = (incidence @ incidence.T).tocsr()
    shared.data /= (2.0 * k - shared.data)
    shared.data[shared.data < 1.0 / 15] = 0.0
    shared.eliminate_zeros()
    actual_snn = analysis.obsp["snn"].tocsr()
    actual_snn.eliminate_zeros()
    assert (actual_snn.sign() != shared.sign()).nnz == 0
    snn_error = maximum_delta(actual_snn, shared)
    assert snn_error < 1e-7, snn_error
    degree_error = maximum_delta(np.diff(actual_snn.indptr), np.diff(shared.indptr))
    np.testing.assert_array_equal(sparse.csgraph.connected_components(actual_snn)[1],
                                  sparse.csgraph.connected_components(shared)[1])
    report.update(snn_degree_max_error=degree_error, knn_recall_tie_aware=float(np.mean(ties)), knn_max_abs_distance_error=value_error,
                  snn_max_abs_weight_error=snn_error, snn_directed_entries=int(shared.nnz),
                  snn_components=int(sparse.csgraph.connected_components(shared, return_labels=False)))
    return shared


def community_reference(snn, assignments, report, root):
    method = json.loads((root / "config.json").read_text())["clustering"]["method"]
    if method == "seurat-louvain":
        snn = snn.copy()
        snn.setdiag(0)
        snn.eliminate_zeros()
    # A CSR diagonal entry contributes once to weighted degree. NetworkX
    # degree counts an undirected self-loop twice.
    graph = nx.from_scipy_sparse_array(snn)
    for node, adjacent in nx.selfloop_edges(graph):
        graph[node][adjacent]["weight"] *= 0.5
    reference = nx.community.louvain_communities(graph, resolution=0.5, seed=42)
    ref_labels = np.empty(len(assignments), dtype=np.int64)
    actual = []
    for index, cells in enumerate(reference):
        ref_labels[list(cells)] = index
    for label in np.unique(assignments):
        actual.append(set(np.flatnonzero(assignments == label)))
    rust_modularity = nx.community.modularity(graph, actual, resolution=0.5)
    ref_modularity = nx.community.modularity(graph, reference, resolution=0.5)
    assert rust_modularity > 0, rust_modularity
    recorded = json.loads((root / "clustering/summary.json").read_text())[0]
    assert abs(rust_modularity - recorded["modularity"]) < 1e-6
    report.update(
        louvain_clusters=len(actual), louvain_reference_clusters=len(reference),
        louvain_cluster_sizes=sorted(map(len, actual), reverse=True),
        louvain_reference_cluster_sizes=sorted(map(len, reference), reverse=True),
        louvain_modularity=rust_modularity, louvain_reference_modularity=ref_modularity,
        louvain_ari=float(adjusted_rand_score(ref_labels, assignments)),
        louvain_nmi=float(normalized_mutual_info_score(ref_labels, assignments)),
    )


def umap_reference(analysis, scores, report, optimize_reference):
    import umap

    distances = cdist(scores, scores, metric="cosine")
    np.fill_diagonal(distances, 0.0)
    indices = np.argsort(distances, axis=1, kind="stable")[:, :30]
    knn_distances = np.take_along_axis(distances, indices, axis=1)
    # Precomputed exact neighbors isolate fuzzy membership from NNDescent.
    graph, _, _ = umap.umap_.fuzzy_simplicial_set(
        scores, 30, np.random.RandomState(42), "cosine", knn_indices=indices,
        knn_dists=knn_distances.astype(np.float32),
    )
    observed = analysis.obsp["connectivities"].tocsr()
    observed.eliminate_zeros()
    graph = graph.tocsr()
    graph.eliminate_zeros()
    graph_error = maximum_delta(observed, graph)
    assert graph_error < 1e-3, graph_error
    layout = analysis.obsm["X_umap"]
    assert layout.shape == (scores.shape[0], 2)
    trust = trustworthiness(scores, layout, n_neighbors=15, metric="cosine")
    assert trust > 0.80, trust
    report.update(
        umap_fuzzy_max_abs_weight_error=graph_error,
        umap_fuzzy_edges_jaccard=float(observed.sign().multiply(graph.sign()).nnz /
                                      (observed.sign() + graph.sign()).nnz),
        umap_trustworthiness_15=float(trust),
    )
    if optimize_reference:
        reference = umap.UMAP(n_neighbors=30, min_dist=0.3, metric="cosine", random_state=42,
                              n_jobs=1, precomputed_knn=(indices, knn_distances)).fit_transform(scores)
        report["umap_reference_trustworthiness_15"] = float(trustworthiness(
            scores, reference, n_neighbors=15, metric="cosine"
        ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mex_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--reference-layout", action="store_true")
    args = parser.parse_args()
    analysis = ad.read_h5ad(args.output_dir / "analysis.h5ad")
    for matrix in (analysis.X, analysis.layers["counts"], *analysis.obsp.values()):
        assert matrix.indices.dtype == matrix.indptr.dtype
        # Run the in-place SciPy kernel on the actual AnnData buffers.
        if matrix is not analysis.obsp["distances"]:
            matrix.eliminate_zeros()
    report = {"versions": {name: version(name) for name in (
        "anndata", "numpy", "scipy", "scanpy", "scikit-learn", "networkx", "umap-learn"
    )}}
    normalized, hvg = qc_normalization_hvg(analysis, args.mex_dir, report)
    scores = scaling_pca(analysis, normalized, hvg, report)
    snn = knn_snn(analysis, scores, report)
    community_reference(snn, analysis.obs["louvain"].astype(str).to_numpy(), report, args.output_dir)
    umap_reference(analysis, scores, report, args.reference_layout)
    result = json.dumps(report, indent=2, allow_nan=False) + "\n"
    (args.output_dir / "analysis-reference.json").write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
