"""Check the Rust PCA export against an independent exact SVD."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import numpy as np
from scipy import io, sparse


def main(binary):
    fixture = Path(__file__).parent / "fixtures" / "clean_10x"
    with TemporaryDirectory() as directory:
        output = Path(directory) / "pca.h5ad"
        report = output.with_suffix(".json")
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", report,
                "--min-genes", "1", "--min-cells", "1", "--max-mt", "1",
                "--normalize", "--hvg-top", "3", "--pca", "--pca-components", "50",
                "--threads", "2", "--export-h5ad", output,
            ],
            check=True,
        )
        data = anndata.read_h5ad(output)
        selected = data.var["highly_variable"].to_numpy()
        loadings = data.varm["PCs"]
        scores = data.obsm["X_pca"]
        info = data.uns["pca"]
        assert loadings.shape == (4, 3) and scores.shape == (4, 3)
        # The fourth gene ties at the HVG cutoff. Centering leaves rank three.
        assert selected.sum() == 4
        assert not loadings[~selected].any()

        matrix = data.X.toarray().astype(np.float64)[:, selected]
        matrix -= matrix.mean(axis=0)
        _, singular_values, vectors = np.linalg.svd(matrix, full_matrices=False)
        assert singular_values[3] < 1e-10
        singular_values = singular_values[:3]
        np.testing.assert_allclose(info["variance"], singular_values**2 / 3, rtol=1e-6)
        np.testing.assert_allclose(
            info["variance_ratio"], singular_values**2 / np.sum(matrix**2), rtol=1e-6
        )
        np.testing.assert_allclose(
            np.abs(vectors[:3] @ loadings[selected]), np.eye(3), atol=2e-6
        )
        np.testing.assert_allclose(scores, matrix @ loadings[selected], atol=2e-6)
        pca = json.loads(report.read_text())["pca"]
        assert pca["components"] == 50 and pca["actual_components"] == 3
        assert data.uns["kira_scg"]["pca"]["actual_components"] == 3


def test_truncated_blocked_projection(binary):
    rng = np.random.default_rng(941)
    with TemporaryDirectory() as directory:
        root = Path(directory)
        fixture = root / "mex"
        fixture.mkdir()
        cells, genes, components = 8201, 36, 8
        counts = np.zeros((cells, genes), dtype=np.int64)
        for cell in range(cells):
            block = (cell % 9) * 4
            counts[cell, block:block + 4] = rng.integers(10, 29, size=4)
            extra = rng.choice(genes, size=3, replace=False)
            counts[cell, extra] += rng.integers(1, 4, size=3)
        io.mmwrite(fixture / "matrix.mtx", sparse.coo_matrix(counts.T), symmetry="general")
        (fixture / "features.tsv").write_text(
            "".join(f"g{i}\tgene{i}\tGene Expression\n" for i in range(genes)),
        )
        (fixture / "barcodes.tsv").write_text("".join(f"c{i}\n" for i in range(cells)))
        output = root / "pca.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", output.with_suffix(".json"),
                "--min-genes", "1", "--min-cells", "1", "--max-mt", "1",
                "--normalize", "--hvg-mode", "scanpy-seurat", "--hvg-top", str(genes),
                "--pca", "--pca-components", str(components), "--pca-oversample", "11",
                "--pca-power-iters", "4", "--threads", "4", "--export-h5ad", output,
            ],
            check=True,
        )
        data = anndata.read_h5ad(output)
        selected = data.var["highly_variable"].to_numpy()
        matrix = data.X.toarray().astype(float)[:, selected]
        matrix -= matrix.mean(axis=0)
        _, singular, right = np.linalg.svd(matrix, full_matrices=False)
        loadings = data.varm["PCs"][selected].astype(float)
        scores = data.obsm["X_pca"].astype(float)
        info = data.uns["pca"]
        measured_singular = np.sqrt(info["variance"] * (cells - 1))
        np.testing.assert_allclose(measured_singular, singular[:components], rtol=2e-4)
        np.testing.assert_allclose(
            info["variance_ratio"], singular[:components]**2 / np.sum(matrix**2), rtol=4e-4,
        )
        np.testing.assert_allclose(loadings.T @ loadings, np.eye(components), atol=1e-6)
        scaled_scores = scores / measured_singular
        np.testing.assert_allclose(scaled_scores.T @ scaled_scores, np.eye(components), atol=2e-6)
        cosines = np.linalg.svd(right[:components] @ loadings, compute_uv=False)
        assert np.all(cosines > 0.999)
        assert np.linalg.norm(scores - matrix @ loadings) / np.linalg.norm(scores) < 3e-3
        observed = np.linalg.norm(matrix - scores @ loadings.T)
        expected = np.linalg.norm(singular[components:])
        np.testing.assert_allclose(observed, expected, rtol=5e-4)


if __name__ == "__main__":
    main(sys.argv[1])
    test_truncated_blocked_projection(sys.argv[1])
