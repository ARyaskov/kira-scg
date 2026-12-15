//! Sequential RNA quality control with original-axis decisions.
use super::filter_dataset;
use crate::{
    Error, Result,
    qc::{compute_gene_qc, compute_gene_qc_for_cells},
    stats::cell_entries,
    types::Dataset,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SequentialFilter {
    pub initial_cells_first: bool,
    pub initial_min_cells: u32,
    pub initial_min_genes: u32,
    pub min_genes: u32,
    pub max_genes: u32,
    pub max_mt: f64,
    pub strict_min: bool,
    pub strict_max: bool,
    pub strict_mt: bool,
    pub final_min_cells: u32,
    /// None preserves imported annotations. An explicit list replaces them.
    pub mt_prefixes: Option<Vec<String>>,
    pub mt_genes: BTreeSet<String>,
}
impl Default for SequentialFilter {
    fn default() -> Self {
        Self {
            initial_cells_first: false,
            initial_min_cells: 3,
            initial_min_genes: 200,
            min_genes: 200,
            max_genes: 2500,
            max_mt: 0.05,
            strict_min: true,
            strict_max: true,
            strict_mt: true,
            final_min_cells: 0,
            mt_prefixes: Some(vec!["MT-".into()]),
            mt_genes: BTreeSet::new(),
        }
    }
}
#[derive(Debug, Serialize)]
pub struct Metrics {
    pub counts: f64,
    pub detected: u32,
    pub mt_fraction: Option<f64>,
}
#[derive(Debug, Serialize)]
pub struct CellDecision {
    pub barcode: String,
    pub original: Metrics,
    pub intermediate: Metrics,
    pub retained: Option<usize>,
    pub reasons: Vec<&'static str>,
}
#[derive(Debug, Serialize)]
pub struct FeatureDecision {
    pub id: String,
    pub original_cells: u32,
    pub final_cells: u32,
    pub retained: Option<usize>,
    pub reason: Option<&'static str>,
}
#[derive(Debug, Serialize)]
pub struct FilterReport {
    pub cells: Vec<CellDecision>,
    pub features: Vec<FeatureDecision>,
    pub stages: Vec<(&'static str, usize, usize)>,
}

fn metrics(data: &Dataset, cell: usize, active: Option<&[bool]>) -> Metrics {
    let mut counts = 0.;
    let mut detected = 0;
    let mut mt = 0.;
    for (g, p) in cell_entries(data.matrix(), cell) {
        if active.is_some_and(|a| !a[g]) {
            continue;
        }
        let v = data
            .integer_counts()
            .map_or_else(|| f64::from(data.matrix().values()[p]), |x| x[p] as f64);
        counts += v;
        detected += 1;
        if data.genes()[g].is_mito {
            mt += v;
        }
    }
    Metrics {
        counts,
        detected,
        mt_fraction: (counts > 0.).then(|| mt / counts),
    }
}

/// Return a single compacted matrix. Intermediate metrics use the feature mask
/// even for cells rejected by the initial detection threshold.
pub fn sequential(mut data: Dataset, cfg: &SequentialFilter) -> Result<(Dataset, FilterReport)> {
    if !(0.0..=1.).contains(&cfg.max_mt)
        || cfg.min_genes > cfg.max_genes
        || cfg.mt_prefixes.iter().flatten().any(String::is_empty)
    {
        return Err(Error::invalid(
            "invalid sequential QC bounds or mitochondrial prefix",
        ));
    }
    if !data.expression().scale.is_raw() || data.n_cells() == 0 || data.n_genes() == 0 {
        return Err(Error::invalid(
            "sequential QC requires a nonempty count matrix",
        ));
    }
    for gene in data.genes_mut() {
        if cfg.mt_prefixes.is_some() || !cfg.mt_genes.is_empty() {
            gene.is_mito = cfg.mt_genes.contains(gene.id.as_ref())
                || cfg.mt_genes.contains(gene.name.as_ref())
                || cfg
                    .mt_prefixes
                    .iter()
                    .flatten()
                    .any(|p| gene.name.starts_with(p));
        }
    }
    let original = compute_gene_qc(data.matrix())?.n_cells;
    let rna: Vec<_> = data.genes().iter().map(|g| g.is_rna()).collect();
    let initial_mask: Vec<_> = (0..data.n_cells())
        .map(|i| {
            !cfg.initial_cells_first
                || metrics(&data, i, Some(&rna)).detected >= cfg.initial_min_genes
        })
        .collect();
    let subset = if cfg.initial_cells_first {
        Some(compute_gene_qc_for_cells(
            data.matrix(),
            Some(&initial_mask),
        )?)
    } else {
        None
    };
    let initial_counts = subset.as_ref().map_or(&original, |q| &q.n_cells);
    let mut active: Vec<bool> = data
        .genes()
        .iter()
        .zip(initial_counts)
        .map(|(g, &n)| g.is_rna() && n >= cfg.initial_min_cells)
        .collect();
    let ng = active.iter().filter(|&&b| b).count();
    let mut nc = 0;
    let mut initial = 0;
    let mut keep = Vec::with_capacity(data.n_cells());
    let mut cells = Vec::with_capacity(data.n_cells());
    for (i, cell) in data.cells().iter().enumerate() {
        let m = metrics(&data, i, Some(&active));
        let mut reasons = vec![];
        let n = m.detected;
        if !initial_mask[i] || (!cfg.initial_cells_first && n < cfg.initial_min_genes) {
            reasons.push("initial_min_genes");
        } else {
            initial += 1;
            if n < cfg.min_genes || (cfg.strict_min && n == cfg.min_genes) {
                reasons.push("min_genes");
            }
            if n > cfg.max_genes || (cfg.strict_max && n == cfg.max_genes) {
                reasons.push("max_genes");
            }
            match m.mt_fraction {
                None => reasons.push("zero_library"),
                Some(v) if v > cfg.max_mt || (cfg.strict_mt && v == cfg.max_mt) => {
                    reasons.push("max_mt")
                }
                _ => {}
            }
        }
        keep.push(reasons.is_empty());
        let retained = reasons.is_empty().then(|| {
            nc += 1;
            nc - 1
        });
        cells.push(CellDecision {
            barcode: cell.id.to_string(),
            original: metrics(&data, i, None),
            intermediate: m,
            retained,
            reasons,
        });
    }
    let last = compute_gene_qc_for_cells(data.matrix(), Some(&keep))?.n_cells;
    let mut nf = 0;
    let features = data
        .genes()
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let reason = if !g.is_rna() {
                Some("non_rna")
            } else if !active[i] {
                Some("initial_min_cells")
            } else if last[i] < cfg.final_min_cells {
                Some("final_min_cells")
            } else {
                None
            };
            active[i] = reason.is_none();
            FeatureDecision {
                id: g.id.to_string(),
                original_cells: original[i],
                final_cells: last[i],
                retained: active[i].then(|| {
                    nf += 1;
                    nf - 1
                }),
                reason,
            }
        })
        .collect();
    let mut stages = vec![("input", data.n_cells(), data.n_genes())];
    if cfg.initial_cells_first {
        stages.extend([
            ("initial_cells", initial, rna.iter().filter(|&&b| b).count()),
            ("initial_features", initial, ng),
        ]);
    } else {
        stages.extend([
            ("initial_features", data.n_cells(), ng),
            ("initial_cells", initial, ng),
        ]);
    }
    stages.extend([("secondary_cells", nc, ng), ("final_features", nc, nf)]);
    let data = filter_dataset(data, &active, &keep)?;
    Ok((
        data,
        FilterReport {
            cells,
            features,
            stages,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Matrix,
        types::{Cell, Gene},
    };
    fn fixture() -> Dataset {
        let m = Matrix::try_from_triplets(
            4,
            3,
            vec![
                (0, 0, 1.),
                (0, 1, 19.),
                (1, 0, 1.),
                (1, 1, 20.),
                (1, 2, 100.),
                (2, 1, 4.),
            ],
        )
        .unwrap()
        .0;
        Dataset::new(
            m,
            ["MT-X", "X", "X"]
                .iter()
                .enumerate()
                .map(|(i, &name)| Gene {
                    id: i.to_string().into(),
                    name: name.into(),
                    kind: None,
                    is_mito: false,
                })
                .collect(),
            (0..4)
                .map(|i| Cell {
                    id: i.to_string().into(),
                })
                .collect(),
        )
        .unwrap()
    }
    #[test]
    fn order_changes_retention() {
        let mut cfg = SequentialFilter {
            initial_min_cells: 2,
            initial_min_genes: 3,
            min_genes: 0,
            max_mt: 1.,
            ..Default::default()
        };
        assert_eq!(sequential(fixture(), &cfg).unwrap().1.stages[2].1, 0);
        cfg.initial_cells_first = true;
        assert_eq!(sequential(fixture(), &cfg).unwrap().1.stages[1].1, 1);
    }
    #[test]
    fn masks_precede_boundaries() {
        let mut cfg = SequentialFilter {
            initial_min_cells: 2,
            initial_min_genes: 0,
            min_genes: 1,
            max_genes: 3,
            ..Default::default()
        };
        let (d, r) = sequential(fixture(), &cfg).unwrap();
        assert_eq!(r.cells[0].reasons, ["max_mt"]);
        assert_eq!(r.cells[1].original.detected, 3);
        assert_eq!(r.cells[1].intermediate.detected, 2);
        assert_eq!(r.cells[2].reasons, ["min_genes"]);
        assert!(r.cells[3].reasons.contains(&"zero_library"));
        assert_eq!(&*d.cells()[0].id, "1");
        assert_eq!(d.n_cells(), 1);
        assert_eq!(d.n_genes(), 2);
        cfg.strict_mt = false;
        cfg.strict_min = false;
        cfg.final_min_cells = 3;
        let (d, r) = sequential(fixture(), &cfg).unwrap();
        assert_eq!(d.n_cells(), 3);
        assert_eq!(d.n_genes(), 1);
        assert_eq!(r.features[1].retained, Some(0));
        cfg.max_genes = 2;
        cfg.strict_max = true;
        assert_eq!(
            sequential(fixture(), &cfg).unwrap().1.cells[0].reasons,
            ["max_genes"]
        );
    }
}
