"""Check the Rust PCA export against an independent exact SVD."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import numpy as np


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
        assert not loadings[~selected].any()

        matrix = data.X.toarray().astype(np.float64)[:, selected]
        matrix -= matrix.mean(axis=0)
        _, singular_values, vectors = np.linalg.svd(matrix, full_matrices=False)
        np.testing.assert_allclose(info["variance"], singular_values**2 / 3, rtol=1e-6)
        np.testing.assert_allclose(
            info["variance_ratio"], singular_values**2 / np.sum(matrix**2), rtol=1e-6
        )
        np.testing.assert_allclose(
            np.abs(vectors @ loadings[selected]), np.eye(3), atol=2e-6
        )
        np.testing.assert_allclose(scores, matrix @ loadings[selected], atol=2e-6)
        pca = json.loads(report.read_text())["pca"]
        assert pca["components"] == 50 and pca["actual_components"] == 3
        assert data.uns["kira_scg"]["pca"]["actual_components"] == 3


if __name__ == "__main__":
    main(sys.argv[1])
