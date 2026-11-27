"""Exercise the installed CLI and independently read its output with AnnData."""

from pathlib import Path
import json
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
        assert data.var_names.tolist() == ["MT-CO1", "ENSG100002", "ENSG100003"]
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

        bad_input = out / "bad-metadata"
        bad_input.mkdir()
        for source in fixture.iterdir():
            contents = source.read_bytes()
            if source.name == "genes.tsv":
                contents = contents.replace(b"GeneX", b"Gene\x00X")
            (bad_input / source.name).write_bytes(contents)
        bad_report = out / "failed-write.json"
        failed_write = subprocess.run(
            [
                binary, "qc", "--input", bad_input, "--out", bad_report,
                "--min-genes", "1", "--min-cells", "1", "--max-mt", "1",
                "--export-h5ad", h5ad,
            ],
            capture_output=True,
        )
        assert failed_write.returncode != 0
        assert b"varlen_unicode" in failed_write.stderr
        assert h5ad.read_bytes() == previous
        assert not bad_report.exists()
        assert not list(out.glob(".kira-scg-*.tmp"))

        for order, genes in (("simultaneous", 3), ("cells-first", 1)):
            report = out / f"{order}.json"
            subprocess.run(
                [
                    binary, "qc", "--input", fixture, "--out", report,
                    "--min-genes", "2", "--min-cells", "2", "--max-mt", "1",
                    "--filter-order", order,
                ],
                check=True,
            )
            summary = json.loads(report.read_text())
            assert summary["filter_order"] == order
            assert summary["after"]["n_genes"] == genes
            assert summary["removal_reasons"]["genes_below_min_cells"] == 3 - genes

        mito = out / "mito.txt"
        mito.write_text("# User-specified mitochondrial set\nGeneX\n")
        report = out / "custom-qc.json"
        result = out / "custom-qc.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", report,
                "--min-genes", "2", "--min-cells", "1", "--max-mt", "0.25",
                "--mito-genes", mito, "--export-h5ad", result,
            ],
            check=True,
        )
        data = anndata.read_h5ad(result)
        assert data.obs_names.tolist() == ["dirty-1"]
        assert data.var["mt"].tolist() == [False, True, False]
        np.testing.assert_allclose(data.obs["pct_mt"], [0.2])
        np.testing.assert_allclose(data.obs["pct_counts_mt"], [20.0])
        assert json.loads(report.read_text())["removal_reasons"] == {
            "cells_below_min_genes": 2,
            "cells_above_max_mito_fraction": 1,
            "genes_below_min_cells": 0,
        }

        report = out / "normalized-only.json"
        output = out / "normalized-only.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--out", report,
                "--min-genes", "2", "--min-cells", "1", "--max-mt", "1",
                "--normalize", "--no-hvg", "--threads", "2", "--export-h5ad", output,
            ],
            check=True,
        )
        summary = json.loads(report.read_text())
        data = anndata.read_h5ad(output)
        assert summary["threads"] == data.uns["kira_scg"]["threads"] == 2
        assert summary["tool_version"] == data.uns["kira_scg"]["tool_version"]
        assert "hvg" not in summary
        assert "highly_variable" not in data.var
        np.testing.assert_array_equal(data.layers["counts"].toarray(), counts)

        invalid = subprocess.run(
            [
                binary, "qc", "--input", out / "missing", "--out", out / "invalid.json",
                "--hvg-mode", "scanpy-seurat",
            ],
            capture_output=True,
        )
        assert invalid.returncode != 0
        assert b"HVG requires normalization" in invalid.stderr
        assert not (out / "invalid.json").exists()


if __name__ == "__main__":
    main(sys.argv[1])
