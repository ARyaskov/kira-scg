use kira_scio::SoaCscMatrix;

use crate::Result;
use crate::hvg::HVGResult;

#[derive(Clone, Copy, Default)]
struct Moments {
    count: usize,
    mean: f64,
    m2: f64,
}

impl Moments {
    fn push(&mut self, value: f64) {
        self.count += 1;
        let delta = value - self.mean;
        self.mean += delta / self.count as f64;
        self.m2 += delta * (value - self.mean);
    }
}

/// Single-batch Scanpy 1.11.5 Seurat flavor with an explicit top-N cutoff.
pub(super) fn run(matrix: &SoaCscMatrix, top_n: usize, bins: usize) -> Result<HVGResult> {
    if bins == 0 {
        return Err(crate::Error::invalid("hvg_bins must be > 0"));
    }

    if matrix.n_cells == 0 {
        return Err(crate::Error::invalid("n_cells is zero"));
    }
    // Undo log1p for dispersion. Add the implicit zeros analytically.
    let mut genes = vec![Moments::default(); matrix.n_genes];
    for (&gene, &value) in matrix.row_idx.iter().zip(&matrix.values) {
        genes[gene].push(f64::from(value).exp_m1());
    }
    let cells = matrix.n_cells as f64;
    let mut selection_means = Vec::with_capacity(genes.len());
    let mut variances = Vec::with_capacity(genes.len());
    let mut dispersions = Vec::with_capacity(genes.len());
    for gene in genes {
        let count = gene.count as f64;
        let mean = gene.mean * count / cells;
        let m2 = gene.m2 + gene.mean.powi(2) * count * (cells - count) / cells;
        let variance = if cells > 1.0 { m2 / (cells - 1.0) } else { 0.0 };
        let safe_mean = if mean == 0.0 { 1e-12 } else { mean };
        selection_means.push(safe_mean.ln_1p());
        variances.push(variance as f32);
        dispersions.push(if variance > 0.0 {
            (variance / safe_mean).ln()
        } else {
            f64::NAN
        });
    }

    let (minimum, maximum) = selection_means
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), &mean| {
            (min.min(mean), max.max(mean))
        });
    let bin = |mean: f64| {
        if minimum == maximum {
            return 0;
        }
        let position = (mean - minimum) / (maximum - minimum) * bins as f64;
        (position.ceil() as usize).saturating_sub(1).min(bins - 1)
    };
    let mut groups = vec![Moments::default(); bins];
    for (&mean, &dispersion) in selection_means.iter().zip(&dispersions) {
        if dispersion.is_finite() {
            groups[bin(mean)].push(dispersion);
        }
    }

    let scores: Vec<_> = selection_means
        .iter()
        .zip(&dispersions)
        .map(|(&mean, &dispersion)| {
            let group = groups[bin(mean)];
            if !dispersion.is_finite() {
                f64::NAN
            } else if group.count == 1 {
                if dispersion == 0.0 { f64::NAN } else { 1.0 }
            } else {
                (dispersion - group.mean) / (group.m2 / (group.count - 1) as f64).sqrt()
            }
        })
        .collect();

    // Scanpy includes all genes tied at the boundary.
    let mut ranked: Vec<_> = scores
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, score)| !score.is_nan())
        .collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    let mut highly_variable = vec![false; matrix.n_genes];
    let mut highly_variable_rank = vec![-1; matrix.n_genes];
    if let Some(cutoff) = top_n.min(ranked.len()).checked_sub(1).map(|i| ranked[i].1) {
        for (rank, &(gene, _)) in ranked
            .iter()
            .take_while(|(_, score)| *score >= cutoff)
            .enumerate()
        {
            highly_variable[gene] = true;
            highly_variable_rank[gene] = rank as i32;
        }
    }

    Ok(HVGResult {
        means: selection_means
            .into_iter()
            .map(|mean| mean as f32)
            .collect(),
        variances,
        dispersions: dispersions.into_iter().map(|value| value as f32).collect(),
        zscores: Some(scores.into_iter().map(|value| value as f32).collect()),
        residuals: None,
        highly_variable,
        highly_variable_rank,
    })
}
