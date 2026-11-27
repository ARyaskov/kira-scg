"""Exercise the installed CLI and independently read its output with AnnData."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import h5py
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
        with h5py.File(h5ad) as raw:
            for path, encoding in {
                "obs/_index": "string-array",
                "var/means": "array",
                "uns/kira_scg/qc": "dict",
                "uns/kira_scg/normalization/method": "string",
                "uns/kira_scg/normalization/scale_factor": "numeric-scalar",
            }.items():
                assert raw[path].attrs["encoding-type"] == encoding, path
        data = anndata.read_h5ad(h5ad)
        counts = np.array([[4, 1, 0], [0, 1, 1]])
        assert data.obs_names.tolist() == ["dirty-1", "dirty-2"]
        assert data.var_names.tolist() == ["MT-CO1", "GeneX", "GeneY"]
        np.testing.assert_array_equal(data.layers["counts"].toarray(), counts)
        np.testing.assert_allclose(
            data.X.toarray(), np.log1p(counts * (10000 / counts.sum(axis=1, keepdims=True))),
            rtol=1e-6,
        )

        previous = h5ad.read_bytes()
        alias_dir = out / "alias"
        alias_dir.mkdir()
        collision = subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", h5ad,
                "--export-h5ad", alias_dir / ".." / h5ad.name,
            ],
            capture_output=True,
        )
        assert collision.returncode != 0
        assert b"output paths must differ" in collision.stderr
        assert h5ad.read_bytes() == previous
        assert not list(out.glob(".kira-scg-*.tmp"))


if __name__ == "__main__":
    main(sys.argv[1])
