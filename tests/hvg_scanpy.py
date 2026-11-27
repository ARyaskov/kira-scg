"""Compare the public CLI's Seurat flavor against the pinned Scanpy release."""

from importlib.metadata import version
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import numpy as np
import scanpy
from scipy import io, sparse


def main(binary):
    assert version("scanpy") == "1.11.5"
    with TemporaryDirectory() as directory:
        root = Path(directory)
        source = root / "mex"
        source.mkdir()
        rng = np.random.default_rng(17)
        counts = rng.poisson(np.geomspace(0.1, 20, 35), size=(37, 35))
        counts[:, 0] = 0
        counts[:, -1] = counts[:, -2]
        io.mmwrite(source / "matrix.mtx", sparse.coo_matrix(counts.T))
        (source / "barcodes.tsv").write_text(
            "".join(f"cell-{i}\n" for i in range(counts.shape[0]))
        )
        (source / "features.tsv").write_text(
            "".join(f"ID{i}\tGene{i}\tGene Expression\n" for i in range(counts.shape[1]))
        )
        output = root / "output.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", source, "--out", root / "report.json",
                "--min-genes", "1", "--min-cells", "0", "--max-mt", "1",
                "--normalize", "--hvg-mode", "scanpy-seurat", "--hvg-top", "9",
                "--hvg-bins", "12", "--export-h5ad", output,
            ],
            check=True,
        )
        data = anndata.read_h5ad(output)
        expected = scanpy.pp.highly_variable_genes(
            data, flavor="seurat", n_top_genes=9, n_bins=12, inplace=False
        )
        np.testing.assert_array_equal(data.var["highly_variable"], expected["highly_variable"])
        for column in ("means", "dispersions", "dispersions_norm"):
            np.testing.assert_allclose(
                data.var[column], expected[column], atol=1e-5, rtol=1e-5, equal_nan=True
            )


if __name__ == "__main__":
    main(sys.argv[1])
