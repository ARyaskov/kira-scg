"""Compare batch-aware HVG export to Scanpy and an independent direct LOESS fit."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from skmisc.loess import loess


def counts_fixture():
    rng = np.random.default_rng(783)
    means = np.geomspace(0.6, 120, 173)
    blocks = []
    for batch in range(2):
        counts = rng.poisson(means, size=(98, len(means)))
        for gene in (35, 70, 113, 149, [90, 128][batch]):
            counts[:, gene] = rng.negative_binomial(
                0.4, 0.4 / (0.4 + means[gene]), len(counts)
            )
            counts[0, gene] *= 5
        blocks.append(counts)
    return blocks


def direct_vst(block):
    mean = block.mean(axis=0)
    variance = block.var(axis=0, ddof=1)
    model = loess(np.log10(mean), np.log10(variance), surface="direct", span=0.3, degree=2)
    model.fit()
    deviations = (block - mean) / 10 ** (model.outputs.fitted_values / 2)
    assert deviations.max() > np.sqrt(len(block))
    return np.minimum(deviations, np.sqrt(len(block))) ** 2


def run_qc(binary, source, output, mode, top, *extra):
    subprocess.run(
        [
            binary, "qc", "--input", source, "--layer", "counts",
            "--out", output.with_suffix(".json"), "--export-h5ad", output,
            "--min-genes", "0", "--min-cells", "0", "--max-mt", "1",
            "--batch-key", "batch", "--hvg-mode", mode, "--hvg-top", str(top),
            *extra,
        ],
        check=True,
    )
    return anndata.read_h5ad(output)


def main(binary):
    blocks = counts_fixture()
    counts = np.vstack(blocks)
    obs = pd.DataFrame(
        {"batch": pd.Categorical(["left"] * len(blocks[0]) + ["right"] * len(blocks[1]))},
        index=[f"cell-{i:03d}" for i in range(len(counts))],
    )
    var = pd.DataFrame(index=[f"gene-{i:03d}" for i in range(counts.shape[1])])
    data = anndata.AnnData(sparse.csr_matrix(counts), obs=obs, var=var)
    data.layers["counts"] = data.X.copy()
    with TemporaryDirectory() as directory:
        root = Path(directory)
        source = root / "input.h5ad"
        data.write_h5ad(source)

        vst = run_qc(binary, source, root / "vst.h5ad", "seurat-v3", 6)
        np.testing.assert_allclose(vst.var["means"], counts.mean(axis=0), rtol=1e-6)
        np.testing.assert_allclose(vst.var["variances"], counts.var(axis=0, ddof=1), rtol=1e-6)
        direct = np.mean(
            [direct_vst(block).sum(axis=0) / (len(block) - 1) for block in blocks], axis=0
        )
        np.testing.assert_allclose(vst.var["variances_norm"], direct, rtol=2e-5, atol=1e-7)

        scanpy_vst = sc.pp.highly_variable_genes(
            data, layer="counts", flavor="seurat_v3", batch_key="batch",
            n_top_genes=6, inplace=False,
        )
        for column in ("highly_variable", "highly_variable_nbatches", "highly_variable_rank"):
            np.testing.assert_array_equal(vst.var[column], scanpy_vst[column])
        # Scanpy uses an interpolated fit. This fixture has a stable ranking
        # and bounds the metric difference for that implementation choice.
        np.testing.assert_allclose(
            vst.var["variances_norm"], scanpy_vst["variances_norm"], rtol=0.05
        )

        delta = np.abs(vst.var["variances_norm"] / scanpy_vst["variances_norm"] - 1)
        assert np.isfinite(delta).all()
        print(f"Scanpy VST: {vst.var.highly_variable.sum()} selected, max relative deviation {delta.max():.6f}")

        normalized_vst = run_qc(
            binary, source, root / "vst-normalized.h5ad", "seurat-v3", 6,
            "--normalize", "--scale-factor", "5000",
        )
        for column in ("means", "variances", "variances_norm", "highly_variable_rank"):
            np.testing.assert_array_equal(vst.var[column], normalized_vst.var[column])

        # Scanpy excludes genes absent from a batch before constructing its bins.
        with_missing = data.copy()
        altered = counts.copy()
        altered[:len(blocks[0]), 19] = 0
        with_missing.layers["counts"] = sparse.csr_matrix(altered)
        dispersion_source = root / "dispersion-input.h5ad"
        with_missing.write_h5ad(dispersion_source)
        measured = run_qc(
            binary, dispersion_source, root / "dispersion.h5ad", "scanpy-seurat", 20,
            "--normalize", "--hvg-bins", "12",
        )
        reference = sc.pp.highly_variable_genes(
            measured.copy(), flavor="seurat", batch_key="batch",
            n_top_genes=20, n_bins=12, inplace=False,
        )
        for column in ("highly_variable", "highly_variable_nbatches"):
            np.testing.assert_array_equal(measured.var[column], reference[column])
        for column in ("means", "dispersions", "dispersions_norm"):
            np.testing.assert_allclose(measured.var[column], reference[column], rtol=1e-5, atol=1e-5)


if __name__ == "__main__":
    main(sys.argv[1])
