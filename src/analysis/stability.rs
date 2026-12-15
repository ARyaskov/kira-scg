//! Stress test candidate partitions using only the current retained cells.
use super::{ClusteringConfig, Config, QcResult};
use crate::{
    Error, Matrix, Result,
    clustering::{self, consensus::Stability},
    graph,
    metadata::CellMetadata,
    neighbors,
    stats::cell_range,
    types::{CscBuffers, Dataset, ExpressionScale, RawCounts},
};

fn retained(values: &[f64], two_sided: bool) -> Vec<usize> {
    let mut sorted = values.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let trim = sorted.len() / 20;
    let low = if two_sided {
        sorted[trim]
    } else {
        f64::NEG_INFINITY
    };
    let high = sorted[sorted.len() - 1 - trim];
    values
        .iter()
        .enumerate()
        .filter_map(|(i, &v)| (v >= low && v <= high).then_some(i))
        .collect()
}

// Copy only the selected CSC columns. Preserve exact counts instead of
// inverting log normalization, and move regression covariates with the cells.
fn subset(qc: &QcResult, rows: &[usize], config: &Config) -> Result<Dataset> {
    let data = &qc.dataset;
    let raw = qc
        .raw_counts()
        .ok_or_else(|| Error::invalid("stability requires retained counts"))?;
    let matrix = data.matrix();
    let mut offsets = Vec::with_capacity(rows.len() + 1);
    offsets.push(0);
    let mut nnz = 0;
    for &r in rows {
        nnz += cell_range(matrix, r).len();
        offsets.push(nnz as u64);
    }
    let mut indices = Vec::with_capacity(nnz);
    let mut real = Vec::new();
    let mut integer = Vec::new();
    match raw {
        RawCounts::Integer(_) => integer.reserve_exact(nnz),
        RawCounts::Real(_) => real.reserve_exact(nnz),
    }
    let mut cells = Vec::with_capacity(rows.len());
    for &r in rows {
        let range = cell_range(matrix, r);
        indices.extend_from_slice(&matrix.row_idx()[range.clone()]);
        match raw {
            RawCounts::Integer(x) => integer.extend_from_slice(&x[range]),
            RawCounts::Real(x) => real.extend_from_slice(&x[range]),
        }
        cells.push(data.cells()[r].clone());
    }
    let genes = data.genes().to_vec();
    let mut subset = match raw {
        RawCounts::Integer(_) => Dataset::from_integer_csc(
            CscBuffers {
                col_ptr: offsets,
                row_idx: indices,
                values: integer,
            },
            genes,
            cells,
            ExpressionScale::RawIntegerCounts,
        )?,
        RawCounts::Real(_) => Dataset::new(
            Matrix::try_from_csc(rows.len(), genes.len(), offsets, indices, real)?,
            genes,
            cells,
        )?,
    };
    if !config.regress.is_empty() {
        let mut metadata = CellMetadata::new(data.n_cells());
        for key in &config.regress {
            if let Some(column) = data.cell_metadata().column(key) {
                metadata.insert(key.clone(), column.clone())?;
            }
        }
        let mut keep = vec![false; data.n_cells()];
        for &row in rows {
            keep[row] = true;
        }
        subset.attach_axis_metadata(
            metadata.filter(&keep, rows.len()),
            CellMetadata::new(data.n_genes()),
        )?;
    }
    Ok(subset)
}

pub(super) fn perturb(
    qc: &QcResult,
    config: &Config,
    cfg: &ClusteringConfig,
) -> Result<Option<Stability>> {
    let n = qc.dataset.n_cells();
    if n < 20 {
        return Ok(None);
    }
    // Bound extra sparse count storage, axis vectors, and probe memberships.
    // PCA, neighbor search and graph construction enforce their own stage limits.
    let bytes = qc
        .dataset
        .nnz()
        .checked_mul(16)
        .and_then(|b| b.checked_add(n.checked_mul(128)?))
        .and_then(|b| b.checked_add(qc.dataset.n_genes().checked_mul(128)?));
    if bytes.is_none_or(|b| b > config.memory_budget_bytes.min(isize::MAX as usize)) {
        return Err(Error::invalid(
            "QC stability workspace exceeds the memory budget",
        ));
    }
    let mut probes = Stability::default();
    let metrics = &qc.cell_qc;
    let genes: Vec<_> = metrics.n_genes.iter().copied().map(f64::from).collect();
    let mt: Vec<_> = metrics.pct_mt.iter().copied().map(f64::from).collect();
    for (values, both) in [(&metrics.n_counts, true), (&genes, true), (&mt, false)] {
        if values.iter().any(|v| !v.is_finite()) {
            continue;
        }
        let rows = retained(values, both);
        if rows.len() == n
            || rows.len() - usize::from(!config.neighbors.include_self) < config.neighbors.k
            || probes.contains(&rows)
        {
            continue;
        }
        let mut probe = super::normalize_retained(subset(qc, &rows, config)?, config)?;
        super::project(&mut probe, config)?;
        let p = probe
            .pca
            .take()
            .ok_or_else(|| Error::invalid("missing stability projection"))?;
        drop(probe);
        let width = p.explained_variance.len();
        if config.neighbors.dimensions.iter().any(|&dim| dim >= width) {
            continue;
        }
        let knn = neighbors::search(&p.scores, rows.len(), width, &config.neighbors)?;
        let (graph, _) = graph::snn_with_diagnostics(
            &knn,
            config.prune,
            config.loops,
            config.memory_budget_bytes,
        )?;
        let result = clustering::cluster(&graph, cfg, None)?;
        probes.push(rows, result.memberships);
    }
    Ok((probes.count() > 0).then_some(probes))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn probes_copy_raw_counts_and_subset_covariates_in_cell_order() {
        use crate::metadata::Column;
        use std::path::Path;
        let data = crate::input::load(Path::new("tests/fixtures/clean_10x"))
            .unwrap()
            .dataset;
        let cfg = Config {
            regress: vec!["cov".into()],
            ..Config::default()
        };
        let mut qc = super::super::normalize_retained(data, &cfg).unwrap();
        let mut meta = CellMetadata::new(4);
        meta.insert("cov".into(), Column::Integer(vec![1, 2, 3, 4]))
            .unwrap();
        qc.dataset
            .attach_axis_metadata(meta, CellMetadata::new(4))
            .unwrap();
        let data = subset(&qc, &[1, 3], &cfg).unwrap();
        assert_eq!(data.integer_counts().unwrap(), &[2, 1, 1, 2]);
        assert_eq!(data.matrix().row_idx(), &[1, 2, 0, 3]);
        assert_eq!(data.cells()[0].id.as_ref(), "cell-2");
        assert!(
            matches!(data.cell_metadata().column("cov"), Some(Column::Integer(v)) if v==&[2,4])
        );
        let real = Dataset::new(
            data.matrix().clone(),
            data.genes().to_vec(),
            data.cells().to_vec(),
        )
        .unwrap();
        let qc = super::super::normalize_retained(real, &Config::default()).unwrap();
        let data = subset(&qc, &[1], &Config::default()).unwrap();
        assert_eq!(data.matrix().values(), &[1., 2.]);
        assert!(data.integer_counts().is_none());
    }

    #[test]
    fn trim_preserves_order_and_does_not_split_boundary_ties() {
        let mut values: Vec<_> = (0..20).map(f64::from).collect();
        assert_eq!(retained(&values, true), (1..19).collect::<Vec<_>>());
        assert_eq!(retained(&values, false), (0..19).collect::<Vec<_>>());
        values[0] = 1.;
        values[19] = 18.;
        assert_eq!(retained(&values, true), (0..20).collect::<Vec<_>>());
    }
}
