"""Independent cross-format and sample identity checks on the public CLI."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats


def run(*args, error=None):
    process = subprocess.run([sys.argv[1], *args], capture_output=True, text=True)
    if error is None:
        assert process.returncode == 0, process.stderr
    else:
        assert process.returncode and error in process.stderr, process.stderr


def check(root):
    obs = pd.DataFrame(
        dict(sample_id=[11, 11, 12, 12, 13, 13], condition=["a"] * 4 + ["b"] * 2,
             batch=["b1", "b2", "b1", "b1", "b2", "b2"],
             donor_id=["d1", "d1", "d2", "d2", "d3", "d3"], cell_type=["T", "B"] * 3,
             passed=[True, False] * 3, large_id=np.arange(6, dtype=np.uint64) + 2**54),
        index=[f"c{i}" for i in range(6)],
    )
    obs["nullable_i"] = pd.array([1, None, -2, 5, 7, 2**54 + 1], dtype="Int64")
    obs["nullable_u"] = pd.array([0, 2, None, 2**63 + 1, 9, 3], dtype="UInt64")
    obs["nullable_b"] = pd.array([False, None, True, True, False, None], dtype="boolean")
    var = pd.DataFrame(
        dict(gene_symbols=["MT-CO1", "A", "B", "antibody"],
             feature_types=["Gene Expression"] * 3 + ["Antibody Capture"],
             chromosome=["MT", "1", "2", "unknown"]),
        index=["ENSG1", "ENSG2", "ENSG3", "adt"],
    )
    counts = np.array([[1, 4, 0, 90], [2, 3, 0, 0], [1, 5, 0, 12],
                       [0, 7, 1, 91], [2, 2, 5, 5], [0, 3, 2, 0]], dtype=np.int64)
    data = ad.AnnData(sparse.csr_matrix(counts), obs=obs, var=var)
    data.layers["counts"] = data.X.copy()
    data.layers["spliced"] = sparse.csc_matrix(counts // 2)
    data.obs["total_counts"] = 999
    source = root / "all.h5ad"
    data.write_h5ad(source)
    rna = data[:, :3].copy()
    rna.var["mt"] = rna.var.gene_symbols.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(rna, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    original = rna.X.copy()
    sc.pp.normalize_total(rna, target_sum=10000)
    sc.pp.log1p(rna)
    qc = ["qc", "--layer", "counts", "--min-genes", "1", "--min-cells", "1",
          "--max-mt", "0.3", "--normalize", "--no-hvg", "--keep-layer", "spliced"]
    keep = rna.obs.pct_counts_mt.to_numpy() <= 30
    for index, policy in enumerate(["rename", "replace"]):
        path = root / f"qc{index}.h5ad"
        run(*qc, "--input", source if index == 0 else root / "qc0.h5ad",
            "--out", path.with_suffix(".json"), "--export-h5ad", path,
            "--metadata-conflicts", policy)
        result = ad.read_h5ad(path)
        assert result.obs_names.tolist() == obs.index[keep].tolist()
        assert result.var_names.tolist() == list(var.index[:3])
        assert result.var.chromosome.tolist() == ["MT", "1", "2"]
        for key in ["nullable_i", "nullable_u", "nullable_b"]:
            pd.testing.assert_series_equal(result.obs[key], obs[key][keep], check_exact=True)
        assert result.obs.passed.dtype.kind == "b"
        assert result.obs.large_id.dtype.kind == "u"
        np.testing.assert_array_equal(result.obs.large_id, obs.large_id[keep])
        np.testing.assert_array_equal(result.obs.input_total_counts, np.full(sum(keep), 999))
        for name in ["total_counts", "n_genes_by_counts", "pct_counts_mt"]:
            np.testing.assert_allclose(result.obs[name], rna.obs[name][keep], rtol=1e-6)
        np.testing.assert_array_equal(result.layers["counts"].toarray(), original[keep].toarray())
        np.testing.assert_array_equal(result.layers["spliced"].toarray(), counts[keep, :3] // 2)
        np.testing.assert_allclose(result.X.toarray(), rna.X[keep].toarray(), rtol=1e-6)
        if index:
            assert result.uns["kira_scg"]["qc"]["mitochondrial_annotation"] == "var/mt"

    # Scanpy alternatively places original IDs in gene_ids and symbols in the index.
    other = data[:, :3].copy()
    other.var["gene_ids"] = other.var_names
    other.var_names = other.var.pop("gene_symbols").astype(str).to_numpy()
    other.write_h5ad(root / "other.h5ad")
    tables = []
    for path in [source, root / "other.h5ad"]:
        output = root / path.stem
        run("markers", "--input", path, "--layer", "counts", "--normalize",
            "--group-by", "cell_type", "--group", "T", "--reference", "B", "--out", output)
        table = pd.read_csv(output / "markers.tsv", sep="\t").set_index("gene_id").sort_index()
        assert list(table.index) == ["ENSG1", "ENSG2", "ENSG3"]
        assert table.loc["ENSG1", "gene_name"] == "MT-CO1"
        for gene, row in table.iterrows():
            values = rna[:, gene].X.toarray().ravel()
            exact = stats.mannwhitneyu(values[::2], values[1::2],
                                       method=stats.PermutationMethod(n_resamples=np.inf))
            np.testing.assert_allclose([row.u_statistic, row.p_value], [exact.statistic, exact.pvalue])
        tables.append(table)
    pd.testing.assert_frame_equal(*tables)

    bulk = ["pseudobulk", "--layer", "counts", "--group-by", "cell_type,sample_id",
            "--categorical", "sample_id", "--export-h5ad"]
    for feature, idx in [("Gene Expression", [0, 1, 2]), ("Antibody Capture", [3])]:
        output = root / feature
        run(*bulk, "--input", source, "--feature-type", feature, "--out", output)
        result = ad.read_h5ad(output / "pseudobulk.h5ad")
        design = pd.read_csv(output / "design.tsv", sep="\t")
        assert list(result.obs_names) == list(design.pseudobulk_id)
        assert set(result.obs.columns) >= {"cell_type", "sample_id", "donor_id", "condition"}
        for i, row in result.obs.iterrows():
            mask = (obs.sample_id == int(row.sample_id)) & (obs.cell_type == row.cell_type)
            assert row.batch == obs.loc[mask, "batch"].iloc[0]
            assert row.batch == design.set_index("pseudobulk_id").at[i, "batch"]
            assert not row.pooled
            np.testing.assert_array_equal(result[i].X.toarray()[0], counts[mask][:, idx].sum(0))
        summary = json.loads((output / "summary.json").read_text())
        assert sorted(r["distinct_units"] for r in summary["replicates"]) == [1, 1, 2, 2]

    run("pseudobulk", "--input", source, "--layer", "counts", "--categorical", "sample_id",
        "--group-by", "sample_id", "--out", root / "mixed")
    mixed = pd.read_csv(root / "mixed/design.tsv", sep="\t").set_index("sample_id")
    assert pd.isna(mixed.at[11, "batch"]) and mixed.at[11, "mixed_or_missing_batch"]
    assert mixed.at[12, "batch"] == "b1" and not mixed.at[12, "mixed_or_missing_batch"]

    custom = data.copy()
    custom.var["gene_ids"] = ["a", "b", "c", "d"]
    custom.var["accession"] = ["A1", "A2", "A3", "A4"]
    custom.write_h5ad(root / "custom.h5ad")
    run(*qc, "--input", root / "custom.h5ad", "--gene-id-column", "accession",
        "--out", root / "custom.json", "--export-h5ad", root / "canonical.h5ad")
    run(*qc, "--input", root / "canonical.h5ad",
        "--out", root / "repeat.json", "--export-h5ad", root / "repeat.h5ad")
    repeated = ad.read_h5ad(root / "repeat.h5ad")
    assert repeated.var_names.tolist() == ["A1", "A2", "A3"]
    assert repeated.var.gene_ids.tolist() == ["a", "b", "c"]

    bad = data.copy()
    bad.obs.loc["c1", "donor_id"] = "d2"
    bad.write_h5ad(root / "bad.h5ad")
    run(*bulk, "--input", root / "bad.h5ad", "--out", root / "invalid", error="inconsistent donor")
    run(*bulk, "--input", root / "bad.h5ad", "--out", root / "composite",
        "--sample-key", "sample_id,donor_id")

    for i, (dtype, value) in enumerate([(np.float64, 2**24 + 1), (np.float64, 1 + 2**-30),
                                        (np.float32, 2**24), (np.float64, 2**53)]):
        floats = counts.astype(dtype)
        floats[0, 0] = value
        data.layers["counts"] = sparse.csr_matrix(floats)
        path = root / f"float{i}.h5ad"
        data.write_h5ad(path)
        output = root / f"bulk{i}"
        run(*bulk, "--input", path, "--out", output, error="raw integer")
        run(*bulk, "--input", path, "--out", output, "--coerce-integral-counts",
            error="exact integers" if i else None)
        if not i:
            result = ad.read_h5ad(output / "pseudobulk.h5ad")
            assert result.X.max() == value
            provenance = json.loads((output / "pipeline_step.json").read_text())
            assert provenance["expression"]["count_provenance"] == "coerced_float64"


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        check(Path(directory))
