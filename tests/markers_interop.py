"""Compare exploratory marker output with SciPy and Scanpy."""

import csv
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats


def main(binary):
    expression = np.array(
        [
            [0, 0, 6], [2, 1, 6], [3, 1, 6], [8, 1, 6], [0, 0, 6],
            [0, 2, 6], [1, 2, 6], [0, 0, 6], [0, 1, 6], [4, 3, 6],
            [2, 1, 6], [0, 0, 6], [20, 21, 22], [9, 1, 0],
        ],
        dtype=np.float32,
    ) / 2
    obs = pd.DataFrame(
        {"condition": pd.Categorical(["A"] * 5 + ["B"] * 7 + ["C", None])},
        index=[f"c{i}" for i in range(len(expression))],
    )
    genes = ["g0", "g1", "constant"]
    data = anndata.AnnData(sparse.csr_matrix(expression), obs=obs, var=pd.DataFrame(index=genes))
    data.uns["log1p"] = {"base": 2}
    with TemporaryDirectory() as scratch:
        path = Path(scratch) / "input.h5ad"
        data.write_h5ad(path)
        for method in ("welch", "wilcoxon"):
            output = Path(scratch) / method
            subprocess.run(
                [
                    binary, "markers", "--input", path, "--expression-scale", "log1p",
                    "--log-base", "2", "--group-by", "condition", "--group", "A",
                    "--reference", "B", "--method", method, "--out", output,
                ] + (["--pvalue-method", "asymptotic"] if method == "wilcoxon" else []),
                check=True,
            )
            with (output / "markers.tsv").open(newline="") as table:
                rows = {row["gene_id"]: row for row in csv.DictReader(table, delimiter="\t")}
            summary = json.loads((output / "summary.json").read_text())
            assert summary["unassigned_cells"] == 1
            assert summary["contrasts"][0]["tested_genes"] == 2
            assert rows["constant"]["status"] == "zero_variance"
            assert rows["constant"]["p_value"] == ""
            reference = data[:12].copy()
            sc.tl.rank_genes_groups(
                reference, "condition", groups=["A"], reference="B",
                method={"welch": "t-test", "wilcoxon": "wilcoxon"}[method],
                tie_correct=True, use_raw=False,
            )
            expected = sc.get.rank_genes_groups_df(reference, group="A").set_index("names")
            left, right = expression[:5], expression[5:12]
            for gene, row_id in zip(genes[:2], range(2)):
                row = rows[gene]
                a, b = left[:, row_id].astype(float), right[:, row_id].astype(float)
                np.testing.assert_allclose(
                    [float(row["mean_group"]), float(row["mean_reference"])],
                    [a.mean(), b.mean()], rtol=1e-12,
                )
                np.testing.assert_allclose(float(row["p_value"]), expected.loc[gene, "pvals"], rtol=1e-12)
                np.testing.assert_allclose(float(row["statistic"]), expected.loc[gene, "scores"], rtol=1e-6)
                np.testing.assert_allclose(
                    float(row["log2_fold_change"]), expected.loc[gene, "logfoldchanges"], rtol=1e-6,
                )
                if method == "welch":
                    result = stats.ttest_ind(a, b, equal_var=False)
                else:
                    result = stats.mannwhitneyu(a, b, method="asymptotic", use_continuity=False)
                    np.testing.assert_allclose(float(row["u_statistic"]), result.statistic, rtol=1e-12)
                    np.testing.assert_allclose(float(row["auroc"]), result.statistic / (len(a) * len(b)), rtol=1e-12)
                np.testing.assert_allclose(float(row["p_value"]), result.pvalue, rtol=1e-12)
            expected_adjusted = stats.false_discovery_control([float(rows[g]["p_value"]) for g in genes[:2]])
            np.testing.assert_allclose([float(rows[g]["p_adjusted"]) for g in genes[:2]], expected_adjusted)


if __name__ == "__main__":
    main(sys.argv[1])
