"""Compare advanced single-cell QC against Scanpy and explicit per-sample statistics."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io, sparse


def cutoff(values, threshold, upper=False, log=False):
    values = np.asarray(values)
    values = values[np.isfinite(values) & ((values > 0) if log else True)]
    if len(values) < 3:
        return None
    scale = np.log1p(values) if log else values
    median = np.median(scale)
    mad = np.median(np.abs(scale - median))
    if mad == 0:
        return None
    distance = threshold * 1.4826 * mad
    return min(median + distance, 1) if upper else np.expm1(max(median - distance, 0))


def run(binary):
    names = ["a1", "a2", "a3", "a4", "a_low", "a_zero", "a_hi_mt",
             "b1", "b2", "b3", "b4"]
    counts = np.array(
        [
            [6, 1, 2, 1], [7, 1, 3, 1], [6, 2, 2, 1], [2, 1, 3, 2],
            [1, 0, 0, 0], [0, 0, 0, 0], [3, 13, 2, 0],
            [90, 1, 10, 0], [109, 2, 9, 0], [98, 1, 10, 0], [105, 2, 10, 1],
        ],
        dtype=np.int64,
    )
    features = ["g0", "g1", "g2", "g3"]
    data = ad.AnnData(sparse.csr_matrix(counts), obs=pd.DataFrame(index=names),
                      var=pd.DataFrame(index=features))
    data.obs["group"] = [name[0] for name in names]
    data.var["mt"] = [False, True, False, False]
    data.var["ribo"] = [False, False, True, False]
    data.var["custom"] = [False, False, False, True]
    with np.errstate(invalid="ignore"):
        sc.pp.calculate_qc_metrics(
            data, qc_vars=["mt", "ribo", "custom"], percent_top=None,
            log1p=False, inplace=True,
        )

    with TemporaryDirectory() as directory:
        root = Path(directory)
        source = root / "mex"
        source.mkdir()
        io.mmwrite(source / "matrix.mtx", sparse.coo_matrix(counts.T), symmetry="general")
        (source / "barcodes.tsv").write_text("\n".join(names) + "\n")
        (source / "features.tsv").write_text(
            "".join(f"{gene}\t{symbol}\tGene Expression\n"
                    for gene, symbol in zip(features, ["Gene", "MT-GENE", "Ribosomal", "Other"]))
        )
        metadata = root / "metadata.tsv"
        data.obs.iloc[::-1].loc[:, ["group"]].rename_axis("barcode").to_csv(metadata, sep="\t")
        ribosomal = root / "ribosomal.txt"
        ribosomal.write_text("# Both aliases refer to one feature.\ng2\nRibosomal\n")
        custom = root / "custom.txt"
        custom.write_text("Other\n")
        summary_path, cells_path = root / "summary.json", root / "cells.tsv"
        final = root / "final.h5ad"
        base = [
            binary, "qc", "--input", source, "--min-genes", "0", "--min-cells", "0",
            "--max-mt", "1",
        ]
        subprocess.run(
            [
                *base, "--metadata", metadata, "--qc-by", "group", "--mad-threshold", "3",
                "--max-counts", "119", "--max-genes", "4", "--min-counts", "1",
                "--ribo-genes", ribosomal, "--qc-gene-set", f"custom={custom}",
                "--out", summary_path, "--cell-qc-tsv", cells_path, "--export-h5ad", final,
            ],
            check=True,
        )

        cells = pd.read_csv(cells_path, sep="\t", index_col="barcode")
        assert cells.index.tolist() == names
        for column in ("total_counts", "n_genes_by_counts", "pct_counts_mt",
                       "total_counts_ribo", "pct_counts_ribo", "total_counts_custom",
                       "pct_counts_custom"):
            np.testing.assert_allclose(cells[column], data.obs[column], rtol=1e-6, equal_nan=True)
        assert cells.loc["a_low", "below_mad_counts"]
        assert cells.loc["a_hi_mt", "above_mad_mt"]
        assert cells.loc["a_zero", "zero_library"]
        assert cells.loc["b2", "above_max_counts"]
        expected = {}
        report = json.loads(summary_path.read_text())["advanced_qc"]
        for group in report["groups"]:
            label = group["label"]
            subset = data.obs[data.obs["group"] == label]
            total, genes, mt = (subset["total_counts"], subset["n_genes_by_counts"],
                                subset["pct_counts_mt"] / 100)
            cutoffs = {
                "min_counts": cutoff(total, 3, log=True),
                "min_genes": cutoff(genes, 3, log=True),
                "max_mt_fraction": cutoff(mt, 3, upper=True),
            }
            keep = (total >= 1) & (total <= 119) & (genes <= 4)
            for name, limit in cutoffs.items():
                reported = group["cutoffs"][name]
                if limit is None:
                    assert reported is None
                else:
                    np.testing.assert_allclose(limit, reported, rtol=1e-6)
                    keep &= {"min_counts": total.ge, "min_genes": genes.ge,
                             "max_mt_fraction": mt.le}[name](limit)
            expected.update(keep.to_dict())
            assert group["before"]["n_cells"] == len(subset)
            assert group["retained_prefilter"]["n_cells"] == keep.sum()
            assert group["final_metrics"]["n_cells"] == keep.sum()
        assert cells["kept"].to_dict() == expected
        result = ad.read_h5ad(final)
        assert result.obs_names.tolist() == [cell for cell in names if expected[cell]]
        np.testing.assert_array_equal(
            result.X.toarray(), counts[cells["kept"].to_numpy()],
        )
        for column in ("total_counts_ribo", "pct_counts_ribo", "total_counts_custom",
                       "pct_counts_custom"):
            np.testing.assert_allclose(
                result.obs[column], data.obs.loc[result.obs_names, column], rtol=1e-6,
            )
        assert {spec["name"]: spec["n_matched_features"] for spec in report["gene_sets"]} == {
            "custom": 1, "ribo": 1,
        }

        after_genes = root / "without-custom-feature.h5ad"
        after_genes_report = after_genes.with_suffix(".json")
        subprocess.run(
            [binary, "qc", "--input", source, "--min-genes", "0", "--min-cells", "6",
             "--max-mt", "1", "--qc-gene-set", f"custom={custom}", "--out",
             after_genes_report, "--export-h5ad", after_genes], check=True,
        )
        filtered = ad.read_h5ad(after_genes)
        assert filtered.var_names.tolist() == features[:3]
        np.testing.assert_array_equal(filtered.obs["total_counts_custom"], 0)
        set_report = json.loads(after_genes_report.read_text())["advanced_qc"]["gene_sets"][0]
        assert set_report["n_matched_features"] == 1 and set_report["n_final_matched_features"] == 0

        empty_kept = root / "zero-kept.h5ad"
        subprocess.run(
            [*base, "--zero-library", "keep", "--out", root / "zero-kept.json",
             "--export-h5ad", empty_kept], check=True,
        )
        kept = ad.read_h5ad(empty_kept)
        assert kept.obs_names.tolist() == names
        assert np.isnan(kept.obs.loc["a_zero", "pct_counts_mt"])

        empty_dropped = root / "zero-dropped.h5ad"
        subprocess.run(
            [*base, "--out", root / "zero-dropped.json", "--export-h5ad", empty_dropped],
            check=True,
        )
        assert ad.read_h5ad(empty_dropped).obs_names.tolist() == [
            cell for cell in names if cell != "a_zero"
        ]


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(strict=True))
