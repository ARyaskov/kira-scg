"""Exercise the installed CLI and independently read its output with AnnData."""

from pathlib import Path
import json
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import h5py
import anndata
import numpy as np
import pandas as pd
from scipy import io, sparse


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

        roundtrip = out / "roundtrip.json"
        subprocess.run([binary, "load", "--input", h5ad, "--out", roundtrip], check=True)
        summary = json.loads(roundtrip.read_text())
        assert summary["expression"]["scale"]["kind"] == "log1p_normalized"
        assert summary["expression"]["source_matrix"] == "X"
        assert not summary["exact_integer_expression"]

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


def test_independent_input(binary):
    with TemporaryDirectory() as directory:
        out = Path(directory)
        fixture = out / "independent.h5ad"
        exact = 2**54 + 1
        cells = pd.DataFrame(
            {
                "cluster": pd.Categorical(["B", None, "A"], categories=["B", "A"], ordered=True),
                "score": [1.5, np.nan, 2.5],
                "sample_id": pd.Categorical(["s1", "s1", "s2"]),
            },
            index=pd.Index(["c1", "c2", "c3"], dtype="string"),
        )
        genes = pd.DataFrame({"gene_name": ["Gene 1", "Gene 2"]}, index=pd.Index(["g1", "g2"], dtype="string"))
        data = anndata.AnnData(
            sparse.csc_matrix(np.array([[0, 1.0], [2.0, 0], [1.5, 0]])),
            obs=cells,
            var=genes,
        )
        counts = np.array([[exact, 0], [0, 2], [3, 0]], dtype=np.uint64)
        data.layers["counts"] = sparse.csr_matrix(counts)
        data.layers["signed_csc"] = sparse.csc_matrix(
            (np.array([3, 0, exact - 1, 1, 2], dtype=np.int64), [2, 1, 0, 0, 1], [0, 4, 5]),
            shape=counts.shape,
        )
        data.layers["dense_counts"] = counts
        data.layers["dense"] = np.array([[0, 1.3], [0, 0], [3.6, 1.0]])
        data.raw = anndata.AnnData(
            sparse.csr_matrix(np.array([[1, 0, 0], [0, 1, 0], [2, 1, 9]], dtype=np.int64)),
            obs=pd.DataFrame(index=cells.index),
            var=pd.DataFrame(index=["g2", "g1", "raw_only"]),
        )
        with anndata.settings.override(allow_write_nullable_strings=True):
            data.write_h5ad(fixture)
            with h5py.File(fixture, "r+") as file:
                assert file["obs/_index"].attrs["encoding-type"] == "nullable-string-array"
                assert file["var/_index"].attrs["encoding-type"] == "nullable-string-array"
                cluster = file["obs/cluster"]
                del cluster["categories"]
                anndata.io.write_elem(cluster, "categories", pd.array(["B", "A"], dtype="string"))
                assert cluster["categories"].attrs["encoding-type"] == "nullable-string-array"

        for layer, features, nnz, scale, integer in (
            ("X", 2, 3, "unknown", False),
            ("counts", 2, 3, "raw_integer_counts", True),
            ("layers/dense", 2, 3, "unknown", False),
            ("raw", 3, 5, "unknown", True),
        ):
            report = out / f"{layer.replace('/', '_')}.json"
            subprocess.run(
                [binary, "load", "--input", fixture, "--layer", layer, "--out", report],
                check=True,
            )
            summary = json.loads(report.read_text())
            assert (summary["n_cells"], summary["n_genes"], summary["nnz"]) == (3, features, nnz)
            assert summary["expression"]["scale"]["kind"] == scale
            assert summary["exact_integer_expression"] == integer

        invalid = subprocess.run(
            [binary, "qc", "--input", fixture, "--out", out / "rejected.json"],
            capture_output=True,
        )
        assert invalid.returncode != 0
        assert b"count-based QC requires raw count expression" in invalid.stderr

        for layer, scale, matrix, names in (
            ("X", "raw-real", data.X.toarray(), genes.index.tolist()),
            ("layers/dense", "raw-real", data.layers["dense"], genes.index.tolist()),
            ("layers/signed_csc", "raw-integer", counts, genes.index.tolist()),
            ("layers/dense_counts", "raw-integer", counts, genes.index.tolist()),
            ("raw", "raw-integer", data.raw.X.toarray(), data.raw.var_names.tolist()),
        ):
            output = out / f"expression-{layer.replace('/', '_')}.h5ad"
            subprocess.run(
                [
                    binary, "qc", "--input", fixture, "--layer", layer, "--expression-scale",
                    scale, "--zero-library", "keep", "--min-genes", "0", "--min-cells", "0", "--max-mt", "1",
                    "--out", output.with_suffix(".json"), "--export-h5ad", output,
                ],
                check=True,
            )
            roundtrip = anndata.read_h5ad(output)
            assert roundtrip.var_names.tolist() == names
            np.testing.assert_array_equal(roundtrip.X.toarray(), matrix.astype(roundtrip.X.dtype))

        exported = out / "roundtrip.h5ad"
        subprocess.run(
            [
                binary, "qc", "--input", fixture, "--layer", "counts", "--min-genes", "1",
                "--min-cells", "1", "--max-mt", "1", "--out", out / "qc.json",
                "--export-h5ad", exported,
            ],
            check=True,
        )
        reloaded = anndata.read_h5ad(exported)
        np.testing.assert_array_equal(reloaded.X.toarray(), counts)
        assert reloaded.obs["cluster"].cat.categories.tolist() == ["B", "A"]
        assert reloaded.obs["cluster"].cat.codes.tolist() == [0, -1, 1]
        assert reloaded.obs["cluster"].cat.ordered
        np.testing.assert_equal(reloaded.obs["score"].to_numpy(), [1.5, np.nan, 2.5])
        assert reloaded.var["gene_name"].tolist() == ["Gene 1", "Gene 2"]

        bulk = out / "pseudobulk"
        subprocess.run(
            [
                binary, "pseudobulk", "--input", fixture, "--layer", "counts",
                "--group-by", "sample_id", "--format", "both", "--export-h5ad", "--out", bulk,
            ],
            check=True,
        )
        expected = np.stack([counts[:2].sum(0), counts[2]]).astype(np.uint64)
        np.testing.assert_array_equal(io.mmread(bulk / "counts.mtx", spmatrix=False).toarray(), expected.T)
        data = anndata.read_h5ad(bulk / "pseudobulk.h5ad")
        np.testing.assert_array_equal(data.X.toarray(), expected)
        np.testing.assert_array_equal(data.obs["library_size"], expected.sum(axis=1))

        for issue, expected_message in (
            ("duplicate-index", b"identifiers must be non-empty and unique"),
            ("missing-index-label", b"contains a missing label"),
            ("missing-category-label", b"contains a missing label"),
            ("invalid-categories", b"invalid categorical dictionary or code"),
            ("short-numeric-column", b"incorrect length"),
            ("negative-expression", b"non-negative"),
            ("wide-index", b"out of range"),
            ("negative-pointer", b"out of range"),
            ("underflow-expression", b"within f32 range"),
        ):
            malformed = out / f"{issue}.h5ad"
            shutil.copyfile(fixture, malformed)
            with h5py.File(malformed, "r+") as file:
                if issue == "duplicate-index":
                    file["var/_index/values"][1] = "g1"
                if issue == "missing-index-label":
                    file["var/_index/mask"][1] = True
                if issue == "missing-category-label":
                    file["obs/cluster/categories/mask"][1] = True
                if issue == "invalid-categories":
                    file["obs/cluster/codes"][0] = 8
                if issue == "short-numeric-column":
                    del file["obs/score"]
                    score = file["obs"].create_dataset("score", data=[2.0])
                    score.attrs.update({"encoding-type": "array", "encoding-version": "0.2.0"})
                if issue == "negative-expression":
                    file["X/data"][0] = -1
                if issue == "wide-index":
                    indices = file["X/indices"][:].astype(np.uint64)
                    indices[0] = 2**32
                    del file["X/indices"]
                    file["X/indices"] = indices
                if issue == "negative-pointer":
                    file["X/indptr"][1] = -1
                if issue == "underflow-expression":
                    file["X/data"][0] = 1e-100
            rejected = subprocess.run(
                [binary, "load", "--input", malformed, "--out", out / "bad.json"],
                capture_output=True,
            )
            assert rejected.returncode != 0
            assert expected_message in rejected.stderr, rejected.stderr
            assert not (out / "bad.json").exists()

        for label, options in (
            ("bad-base", ["--expression-scale", "log1p", "--log-base", "1"]),
            ("false-integer", ["--expression-scale", "raw-integer"]),
        ):
            report = out / f"{label}.json"
            rejected = subprocess.run(
                [binary, "load", "--input", fixture, *options, "--out", report],
                capture_output=True,
            )
            assert rejected.returncode != 0
            assert not report.exists()

        with h5py.File(fixture, "r+") as file:
            file["X/indices"][0] = 3
        rejected = subprocess.run(
            [binary, "load", "--input", fixture, "--out", out / "bad.json"],
            capture_output=True,
        )
        assert rejected.returncode != 0
        assert b"invalid H5AD sparse pointers" in rejected.stderr
        assert not (out / "bad.json").exists()


if __name__ == "__main__":
    main(sys.argv[1])
    test_independent_input(sys.argv[1])
