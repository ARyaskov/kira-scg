"""Evaluate PBMC3k embedding quality and ANN recall on fixed native PCA scores."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import sklearn
from scipy.spatial.distance import cdist
from sklearn.manifold import TSNE, trustworthiness


def table(path):
    with path.open() as f:
        rows = list(csv.reader(f, delimiter="\t"))[1:]
    return [r[0] for r in rows], np.asarray([r[1:] for r in rows], dtype=np.float32)


def nearest(x, k, metric):
    dist = cdist(x, x, metric=metric)
    np.fill_diagonal(dist, np.inf)
    return np.argsort(dist, axis=1, kind="stable")[:, :k]


def overlap(a, b):
    assert a.shape == b.shape
    return sum(len(set(i) & set(j)) for i, j in zip(a, b)) / a.size


def evaluate(binary, root, tmp):
    source = root / "pca/embeddings.tsv"
    ids, coords = table(source)
    x = coords[:, :10]
    assert x.shape == (2638, 10)
    euclidean = nearest(x, 20, "euclidean")
    cosine = nearest(x, 15, "cosine")
    report = {"seeds": [], "sklearn": sklearn.__version__}

    def stage(name, seed, *options):
        path = tmp / f"{name}-{seed}"
        subprocess.run([binary, name, "--input", source, "--out", path, "--dims", "1:10",
                        "--threads", "4", "--seed", str(seed), *options], check=True)
        if name == "neighbors":
            data = json.loads(path.read_text())
            assert data["ids"] == ids and data["method"] == "approximate"
            return np.array(data["indices"]).reshape(len(x), 20)
        labels, z = table(path)
        assert ids == labels and z.shape == (len(x), 2) and np.isfinite(z).all()
        return z

    first = None
    for seed in (42, 43, 44):
        ann = stage("neighbors", seed, "--neighbor-method", "approximate", "--neighbors", "20")
        recall = overlap(ann, euclidean)
        assert recall >= 0.95, recall
        z = stage("umap", seed, "--neighbors", "30", "--min-dist", "0.3", "--metric", "cosine")
        nearby = nearest(z, 15, "euclidean")
        if first is None:
            first = nearby
        report["seeds"].append(dict(seed=seed, hnsw_recall20=recall,
                                    umap_trust15=trustworthiness(x, z, n_neighbors=15, metric="cosine"),
                                    umap_recall15=overlap(cosine, nearby),
                                    umap_overlap15_with_first=overlap(first, nearby)))
    tsne = stage("tsne", 42, "--method", "barnes-hut", "--iterations", "500", "--init", "pca")
    model = TSNE(init="pca", random_state=42, perplexity=30, max_iter=500, learning_rate=200,
                 method="barnes_hut", angle=0.5, n_jobs=1)
    ref = model.fit_transform(x)
    for name, z in [("native", tsne), ("sklearn", ref)]:
        report[f"tsne_{name}"] = dict(trust15=trustworthiness(x, z, n_neighbors=15),
                                      recall15=overlap(euclidean[:, :15], nearest(z, 15, "euclidean")))
    report["sklearn_kl"] = float(model.kl_divergence_)
    return report


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        result = evaluate(Path(sys.argv[1]).resolve(), Path(sys.argv[2]), Path(directory))
    print(json.dumps(result, indent=2, allow_nan=False))
