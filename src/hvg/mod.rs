pub mod kira;
pub mod scanpy;
mod seurat;
pub mod stats;

#[derive(Debug, Clone, Copy)]
pub enum HVGMode {
    LegacyDispersion,
    ScanpySeurat,
    Kira,
}

impl HVGMode {
    pub fn name(self) -> &'static str {
        match self {
            Self::LegacyDispersion => "legacy-dispersion",
            Self::ScanpySeurat => "scanpy-seurat",
            Self::Kira => "kira",
        }
    }
}

pub struct HVGResult {
    pub means: Vec<f32>,
    pub variances: Vec<f32>,
    pub dispersions: Vec<f32>,
    pub zscores: Option<Vec<f32>>,
    pub residuals: Option<Vec<f32>>,
    pub highly_variable: Vec<bool>,
    pub highly_variable_rank: Vec<i32>,
}

pub fn run_hvg(
    matrix: &kira_scio::SoaCscMatrix,
    mode: HVGMode,
    top_n: usize,
    bins: usize,
) -> crate::error::Result<HVGResult> {
    if matches!(mode, HVGMode::ScanpySeurat) {
        return seurat::run(matrix, top_n, bins);
    }
    let (means, variances) = stats::gene_mean_variance(matrix)?;
    match mode {
        HVGMode::LegacyDispersion => scanpy::run_scanpy_hvg(means, variances, top_n, bins),
        HVGMode::Kira => kira::run_kira_hvg(means, variances, top_n),
        HVGMode::ScanpySeurat => unreachable!(),
    }
}

/// Deterministic order: descending score, ascending index. `total_cmp` handles NaN.
#[inline]
pub(crate) fn cmp_desc_then_idx(a: &(f32, usize), b: &(f32, usize)) -> std::cmp::Ordering {
    b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1))
}

/// O(n) partial select of the top `top_n` scores, then sort the head.
pub(crate) fn select_top_indices(scores: &[f32], top_n: usize) -> (Vec<bool>, Vec<i32>) {
    let n = scores.len();
    let top = top_n.min(n);
    let mut pairs: Vec<(f32, usize)> = scores.iter().enumerate().map(|(i, &s)| (s, i)).collect();
    if top > 0 && top < n {
        pairs.select_nth_unstable_by(top - 1, cmp_desc_then_idx);
    }
    let head = &mut pairs[..top];
    head.sort_by(cmp_desc_then_idx);

    let mut keep = vec![false; n];
    let mut rank = vec![-1i32; n];
    for (r, &(_, idx)) in head.iter().enumerate() {
        keep[idx] = true;
        rank[idx] = r as i32;
    }
    (keep, rank)
}
