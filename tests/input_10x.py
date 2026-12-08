"""Compare equivalent Cell Ranger MEX and compressed HDF5 fixtures."""

import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import h5py
import numpy as np


def main(binary):
    with TemporaryDirectory() as directory:
        root = Path(directory)
        mex = root / "mex"
        mex.mkdir()
        # Three feature rows: two genes and one abundant antibody.
        ids = ("ENSG1", "ENSG2", "AB1")
        names = ("MT-GENE", "GENE", "Antibody")
        modalities = ("Gene Expression", "Gene Expression", "Antibody Capture")
        barcodes = ("AA-1", "BB-1")
        large = 2**54
        with gzip.open(mex / "sample_features.tsv.gz", "wt") as stream:
            stream.write("".join("\t".join(values) + "\n" for values in zip(ids, names, modalities)))
        with gzip.open(mex / "sample_barcodes.tsv.gz", "wt") as stream:
            stream.write("\n".join(barcodes) + "\n")
        with gzip.open(mex / "sample_matrix.mtx.gz", "wt") as stream:
            stream.write(
                "%%MatrixMarket matrix coordinate integer general\n"
                f"3 2 6\n1 1 2\n2 1 {large}\n2 1 1\n3 1 90\n2 2 4\n3 2 70\n"
            )

        h5 = root / "filtered_feature_bc_matrix.h5"
        with h5py.File(h5, "w") as file:
            matrix = file.create_group("matrix")
            for key, value in {
                "shape": [3, 2],
                "indices": [1, 2, 0, 1, 0, 2, 1],
                "indptr": [0, 4, 7],
            }.items():
                matrix.create_dataset(key, data=np.array(value, dtype=np.uint32), compression="gzip")
            matrix.create_dataset(
                "data", data=np.array([large, 90, 2, 1, 0, 70, 4], dtype=np.uint64),
                compression="gzip",
            )
            matrix["barcodes"] = np.asarray(barcodes, dtype="S18")
            features = matrix.create_group("features")
            features["id"] = np.asarray(ids, dtype="S12")
            features["name"] = np.asarray(names, dtype="S20")
            features["feature_type"] = np.asarray(modalities, dtype="S24")

        original = h5.read_bytes()
        unsafe_output = subprocess.run(
            [binary, "load", "--input", h5, "--out", h5],
            capture_output=True,
        )
        assert unsafe_output.returncode != 0
        assert b"would replace an input file" in unsafe_output.stderr
        assert h5.read_bytes() == original

        expected = np.array([[2, large + 1], [0, 4]], dtype=np.uint64)
        for label, source in (("10x-mex", mex), ("10x-hdf5", h5)):
            report = root / f"{label}.json"
            subprocess.run([binary, "load", "--input", source, "--out", report], check=True)
            loaded = json.loads(report.read_text())
            assert loaded["input_format"] == label
            assert loaded["n_genes"] == 3 and loaded["non_rna_features"] == 1

            output = root / f"{label}.h5ad"
            subprocess.run(
                [
                    binary, "qc", "--input", source, "--out", report,
                    "--min-genes", "1", "--min-cells", "1", "--max-mt", "0.5",
                    "--normalize", "--no-hvg", "--export-h5ad", output,
                ],
                check=True,
            )
            assert json.loads(report.read_text())["excluded_non_rna_features"] == 1
            data = anndata.read_h5ad(output)
            assert data.obs_names.tolist() == list(barcodes)
            assert data.var_names.tolist() == list(ids[:2])
            assert data.var["feature_type"].tolist() == list(modalities[:2])
            np.testing.assert_array_equal(data.layers["counts"].toarray(), expected)
            assert data.layers["counts"].dtype.kind in "iu"
            np.testing.assert_array_equal(
                data.obs["total_counts"], expected.astype(np.float64).sum(axis=1),
            )
            np.testing.assert_allclose(data.obs["pct_counts_mt"], [200 / (large + 3), 0])
            np.testing.assert_allclose(
                data.X.toarray(),
                np.log1p(expected * (10000 / expected.sum(axis=1, keepdims=True))),
                rtol=1e-6,
            )
            raw = root / f"{label}-raw.h5ad"
            subprocess.run(
                [
                    binary, "qc", "--input", source, "--out", report,
                    "--min-genes", "1", "--min-cells", "1", "--max-mt", "0.5",
                    "--export-h5ad", raw,
                ],
                check=True,
            )
            unnormalized = anndata.read_h5ad(raw)
            assert unnormalized.X.dtype.kind in "iu"
            np.testing.assert_array_equal(unnormalized.X.toarray(), expected)

        for name, key, values, dtype, expected_error in (
            ("wide-index", "indices", [2**32, 2, 0, 1, 0, 2, 1], np.uint64, b"out of range"),
            ("negative-index", "indices", [-1, 2, 0, 1, 0, 2, 1], np.int32, b"out of range"),
            ("zero-invalid-index", "indices", [1, 2, 0, 1, 3, 2, 1], np.uint32, b"sparse pointers"),
            ("invalid-pointer", "indptr", [0, 8, 7], np.uint64, b"sparse pointers"),
            ("overflow", "data", [2**64 - 1, 90, 2, 1, 0, 70, 4], np.uint64, b"exceeds u64 range"),
        ):
            malformed = root / f"{name}.h5"
            shutil.copyfile(h5, malformed)
            with h5py.File(malformed, "r+") as file:
                del file[f"matrix/{key}"]
                file["matrix"][key] = np.asarray(values, dtype=dtype)
            report = root / f"{name}.json"
            failure = subprocess.run(
                [binary, "load", "--input", malformed, "--out", report], capture_output=True,
            )
            assert failure.returncode != 0 and expected_error in failure.stderr, failure.stderr
            assert not report.exists()


if __name__ == "__main__":
    main(sys.argv[1])
