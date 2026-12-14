"""Exercise the public converters through AnnData and optionally the Rust CLI."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

CONVERTER = Path(__file__).resolve().parents[1] / "scripts" / "convert_scg.py"
COUNTS = np.array([[2**54 + 1, 0, 11], [2, 7, 0]], dtype=np.uint64)
CELLS = ["002", "001"]
GENES = ["g3", "g1", "g2"]
OBS = pd.DataFrame(
    {"sample_id": pd.Categorical(["S2", "S1"], categories=["S1", "S2"], ordered=True)},
    index=CELLS,
)
VAR = pd.DataFrame({"gene_name": ["Same", "Other", "Same"]}, index=GENES)


def call_converter(source, output, *extra, error=None):
    result = subprocess.run(
        [
            sys.executable, CONVERTER, "--input", source, "--out", output,
            "--block-bytes", "9", *extra,
        ],
        capture_output=True, text=True,
    )
    if error is None:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode != 0 and error in result.stderr, result.stderr


def assert_matrix(path, expected=COUNTS, features=GENES):
    result = ad.read_h5ad(path)
    assert result.obs_names.tolist() == CELLS
    assert result.var_names.tolist() == features
    values = result.X.toarray() if sparse.issparse(result.X) else result.X
    assert values.dtype == expected.dtype
    np.testing.assert_array_equal(values, expected)
    return result


def test_zarr(root):
    source = root / "source.zarr"
    data = ad.AnnData(sparse.csr_matrix(COUNTS + 13), obs=OBS, var=VAR)
    data.layers["counts_csc"] = sparse.csc_matrix(COUNTS)
    data.raw = ad.AnnData(COUNTS[:, :2], obs=OBS, var=VAR.iloc[:2])
    data.write_zarr(source, chunks=(1, 2))

    csr = root / "csr.h5ad"
    call_converter(source, csr)
    result = assert_matrix(csr, COUNTS + 13)
    assert sparse.isspmatrix_csr(result.X)
    assert "kira_scg" not in result.uns

    output = root / "csc.h5ad"
    call_converter(source, output, "--layer", "layers/counts_csc", "--counts")
    result = assert_matrix(output)
    assert sparse.isspmatrix_csc(result.X)
    pd.testing.assert_frame_equal(result.obs, OBS)
    assert result.var["gene_name"].tolist() == VAR["gene_name"].tolist()
    assert json.loads(result.uns["kira_scg"]["expression_scale"]) == {"kind": "raw_integer_counts"}

    dense = root / "raw.h5ad"
    call_converter(source, dense, "--layer", "raw", "--counts")
    result = assert_matrix(dense, COUNTS[:, :2], GENES[:2])
    assert not sparse.issparse(result.X)

    # The output from a later failed conversion must never replace an existing file.
    call_converter(source, output, error=str(output))
    assert_matrix(output)

    invalid = root / "not-created.h5ad"
    call_converter(source, invalid, "--layer", "layers/missing", error="missing")
    assert not invalid.exists()
    return output


def test_mudata(root):
    source = root / "source.h5mu"
    rna = ad.AnnData(sparse.csr_matrix(COUNTS + 13), obs=OBS, var=VAR)
    rna.layers["counts"] = sparse.csr_matrix(COUNTS)
    protein = ad.AnnData(
        np.array([[1], [3]], dtype=np.int32), obs=pd.DataFrame(index=["003", CELLS[0]]),
        var=pd.DataFrame(index=["Antibody"]),
    )
    global_obs = pd.DataFrame(
        {"batch": pd.Categorical(["B1", "B3", "B2"]), "sample_id": ["Other"] * 3},
        index=[CELLS[1], "003", CELLS[0]],
    )
    with h5py.File(source, "w", userblock_size=512) as file:
        file.attrs.update({"encoding-type": "MuData", "encoding-version": "0.1.0", "axis": 0})
        modalities = file.create_group("mod")
        ad.io.write_elem(modalities, "rna", rna)
        ad.io.write_elem(modalities, "protein", protein)
        ad.io.write_elem(file, "obs", global_obs)
        ad.io.write_elem(file, "obsmap", {"rna": np.array([2, 0, 1], dtype=np.uint32)})

    output = root / "rna.h5ad"
    call_converter(source, output, error="MuData requires --modality")
    assert not output.exists()
    call_converter(source, output, "--modality", "rna", "--layer", "layers/counts", "--counts",
                   "--include-global-obs")
    result = assert_matrix(output)
    assert result.obs["batch"].tolist() == ["B2", "B1"]
    pd.testing.assert_series_equal(result.obs["sample_id"], OBS["sample_id"])
    assert result.uns["kira_scg_conversion"]["modality"] == "rna"
    assert result.var["feature_type"].tolist() == ["Gene Expression"] * len(GENES)

    protein_output = root / "protein.h5ad"
    call_converter(source, protein_output, "--modality", "protein", "--counts")
    protein_result = ad.read_h5ad(protein_output)
    assert protein_result.obs_names.tolist() == ["003", CELLS[0]]
    assert protein_result.var_names.tolist() == ["Antibody"]
    assert protein_result.var["feature_type"].tolist() == ["protein"]
    np.testing.assert_array_equal(protein_result.X, [[1], [3]])

    with h5py.File(source, "r+") as file:
        file["obsmap/rna"][:] = [1, 0, 2]
    bad_mapping = root / "bad-mapping.h5ad"
    call_converter(source, bad_mapping, "--modality", "rna", "--include-global-obs",
                   error="observation identities disagree")
    assert not bad_mapping.exists()
    return output


def test_loom(root):
    source = root / "source.loom"
    with h5py.File(source, "w") as file:
        file.create_group("attrs")["LOOM_SPEC_VERSION"] = "3.0.0"
        file["matrix"] = COUNTS.T + 13
        file.create_group("layers")["observed"] = COUNTS.T
        file["layers"]["estimated"] = (COUNTS % 97).astype(np.float64).T / 2
        var = file.create_group("row_attrs")
        var["other_id"] = GENES
        var["Gene"] = VAR["gene_name"].tolist()
        obs = file.create_group("col_attrs")
        obs["CellID"] = CELLS
        obs["sample_id"] = OBS["sample_id"].tolist()
        obs["embedding"] = np.arange(4).reshape(2, 2)
        file.create_group("row_graphs")
        file.create_group("col_graphs")

    output = root / "loom.h5ad"
    call_converter(source, output, "--feature-id", "other_id", "--layer", "layers/observed",
                   "--counts")
    result = assert_matrix(output)
    assert result.var["gene_name"].tolist() == VAR["gene_name"].tolist()
    assert result.obs["sample_id"].tolist() == OBS["sample_id"].tolist()
    assert result.uns["kira_scg_conversion"]["skipped_obs_attributes"].tolist() == ["embedding"]

    estimated = root / "estimated.h5ad"
    call_converter(source, estimated, "--feature-id", "other_id", "--layer", "layers/estimated",
                   "--counts")
    result = assert_matrix(estimated, (COUNTS % 97).astype(np.float64) / 2)
    assert json.loads(result.uns["kira_scg"]["expression_scale"]) == {"kind": "raw_real_counts"}

    with h5py.File(source, "r+") as file:
        file["layers/estimated"][2, 1] = np.inf
    invalid = root / "nonfinite.h5ad"
    call_converter(source, invalid, "--feature-id", "other_id", "--layer", "layers/estimated",
                   "--counts", error="finite and nonnegative")
    assert not invalid.exists()
    return output


def test_rust_cli(root, binary, sources):
    for source in sources:
        output = root / f"{source.stem}-bulk"
        subprocess.run(
            [binary, "pseudobulk", "--input", source, "--group-by", "sample_id",
             "--format", "tsv", "--out", output], check=True,
        )
        # Dictionary order differs from input order. Match samples before comparing.
        samples = pd.read_csv(output / "samples.tsv", sep="\t", dtype=str)
        counts = pd.read_csv(output / "counts.tsv", sep="\t", index_col="gene_id", dtype=str)
        counts.columns = samples.set_index("pseudobulk_id").loc[counts.columns, "group_sample_id"]
        assert counts.index.tolist() == GENES
        expected = {sample: [str(value) for value in row]
                    for sample, row in zip(OBS["sample_id"], COUNTS)}
        assert counts.to_dict(orient="list") == expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        root = Path(directory)
        sources = [test_zarr(root), test_mudata(root), test_loom(root)]
        if args.binary is not None:
            test_rust_cli(root, args.binary.resolve(strict=True), sources)
    print("AnnData conversion checks passed.")
    if args.binary is not None:
        print("Rust pseudobulk counts matched every converted input by gene and sample.")


if __name__ == "__main__":
    main()
