"""Exercise the installed CLI and independently read its output with AnnData."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import numpy as np


def main(binary):
    fixture = Path(__file__).parent / "fixtures" / "dirty_10x"
    with TemporaryDirectory() as directory:
        out = Path(directory)
        h5ad = out / "counts.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", out / "report.json",
                "--min-genes", "2", "--min-cells", "1", "--max-mt", "1",
                "--normalize", "--export-h5ad", h5ad,
            ],
            check=True,
        )
        data = anndata.read_h5ad(h5ad)
        counts = np.array([[4, 1, 0], [0, 1, 1]])
        assert data.obs_names.tolist() == ["dirty-1", "dirty-2"]
        assert data.var_names.tolist() == ["MT-CO1", "GeneX", "GeneY"]
        np.testing.assert_array_equal(data.layers["counts"].toarray(), counts)
        np.testing.assert_allclose(
            data.X.toarray(), np.log1p(counts * (10000 / counts.sum(axis=1, keepdims=True))),
            rtol=1e-6,
        )


if __name__ == "__main__":
    main(sys.argv[1])
