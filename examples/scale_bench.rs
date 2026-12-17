//! Scale a PBMC3k bootstrap in memory and apply a fixed dense probe.
use faer::{Mat, Par};
use kira_scg::{
    Matrix, analysis, input,
    pca::LinearOperator,
    scale::{ScaledExpression, ScalingConfig},
};
use rand::{RngExt, SeedableRng};
use serde_json::json;
use std::{path::Path, time::Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [mex, n] = args.as_slice() else {
        return Err("usage: scale_bench PBMC3K_MEX CELLS".into());
    };
    let n: usize = n.parse()?;
    if !(2..=1_000_000).contains(&n) {
        return Err("expected 2 through 1000000 cells".into());
    }
    let config = analysis::Config {
        hvg_top: 1000,
        ..Default::default()
    };
    let (qc, _) = analysis::preprocess(input::load(Path::new(mex))?.dataset, &config)?;
    let mut map = vec![None; qc.dataset.n_genes()];
    let mut width = 0;
    for (i, &keep) in qc
        .hvg
        .as_ref()
        .ok_or("missing HVGs")?
        .highly_variable
        .iter()
        .enumerate()
    {
        if keep {
            map[i] = Some(width as u32);
            width += 1;
        }
    }
    let source = qc.dataset.matrix();
    let columns: Vec<Vec<_>> = (0..source.n_cells())
        .map(|i| {
            (source.col_ptr()[i] as usize..source.col_ptr()[i + 1] as usize)
                .filter_map(|j| map[source.row_idx()[j] as usize].map(|g| (g, source.values()[j])))
                .collect()
        })
        .collect();
    let mut rng = rand::rngs::StdRng::seed_from_u64(42);
    let draws: Vec<_> = (0..n).map(|_| rng.random_range(0..columns.len())).collect();
    let nnz = draws
        .iter()
        .try_fold(0usize, |s, &i| s.checked_add(columns[i].len()))
        .filter(|&s| s <= 120_000_000)
        .ok_or("fixture exceeds the stored-entry limit")?;
    let mut offsets = Vec::with_capacity(n + 1);
    let mut rows = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);
    offsets.push(0);
    for i in draws {
        for &(row, value) in &columns[i] {
            rows.push(row);
            values.push(value);
        }
        offsets.push(rows.len() as u64);
    }
    let matrix = Matrix::try_from_csc(n, width, offsets, rows, values)?;
    let genes: Vec<_> = (0..width).collect();
    let probe = Mat::from_fn(width, 1, |i, _| ((i % 17) as f64 - 8.) / 8.);
    let mut previous = None;
    for trial in 1..=3 {
        let start = Instant::now();
        let op = ScaledExpression::new(&matrix, &genes, ScalingConfig::default())?;
        let scale_s = start.elapsed().as_secs_f64();
        let start = Instant::now();
        let result = op.multiply(&probe, Par::Seq)?;
        let product_s = start.elapsed().as_secs_f64();
        let energy = (0..n).map(|i| result[(i, 0)].powi(2)).sum::<f64>();
        if !energy.is_finite() || energy == 0. || previous.is_some_and(|p| p != energy) {
            return Err("invalid or inconsistent projection".into());
        }
        previous = Some(energy);
        println!(
            "{}",
            json!({"trial":trial,"cells":n,"genes":width,"nnz":nnz,
            "scale_s":scale_s,"product_s":product_s,"energy":energy})
        );
    }
    Ok(())
}
