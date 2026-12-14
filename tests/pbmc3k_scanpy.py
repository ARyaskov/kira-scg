"""Compare the two PBMC3k QC exports with Scanpy on the original 10x input."""

from pathlib import Path
import sys

import anndata
import numpy as np
import scanpy as sc


def check(root):
    source = root / "filtered_gene_bc_matrices/hg19"
    raw = sc.read_10x_mtx(source, var_names="gene_ids")
    assert raw.shape == (2700, 32738)
    sc.pp.filter_genes(raw, min_cells=1)
    assert raw.shape == (2700, 16634) and raw.X.nnz == 2286884
    raw.var["mt"] = raw.var.gene_symbols.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(raw, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    normalized = raw.copy()
    sc.pp.normalize_total(normalized, target_sum=10000)
    sc.pp.log1p(normalized)
    for mode, flavor, matrix in [
        ("scanpy-seurat", "seurat", normalized), ("seurat-v3", "seurat_v3", raw)
    ]:
        observed = anndata.read_h5ad(root / f"{mode}.h5ad")
        assert raw.obs_names.equals(observed.obs_names) and raw.var_names.equals(observed.var_names)
        assert (raw.X != observed.layers["counts"]).nnz == 0
        for col in ["total_counts", "n_genes_by_counts", "pct_counts_mt"]:
            np.testing.assert_allclose(observed.obs[col], raw.obs[col], rtol=1e-6)
        error = abs(normalized.X - observed.X).max()
        assert error < 2e-6, error
        ref = sc.pp.highly_variable_genes(matrix, flavor=flavor, n_top_genes=2000, inplace=False)
        selected = observed.var.highly_variable
        overlap = int((ref.highly_variable & selected).sum())
        print(f"Scanpy {flavor} shared HVGs {overlap}/2000, max absolute log1p error {error:.8g}")
        assert selected.sum() == ref.highly_variable.sum() == 2000
        if flavor == "seurat":
            np.testing.assert_array_equal(selected, ref.highly_variable)
        else:
            assert overlap >= 1900
            scores = observed.var.variances_norm
            delta = abs(scores / ref.variances_norm - 1)
            assert np.isfinite(delta).all()
            print(f"VST median and max relative deviation {delta.median():.6f}, {delta.max():.6f}")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
