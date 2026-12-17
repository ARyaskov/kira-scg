//! Benchmark index creation, querying and approximate recall on generated points.
use std::time::Instant;

use kira_scg::{
    neighbors::{NeighborConfig, NeighborIndex, NeighborMethod},
    pipeline::with_threads,
};
use rand::{RngExt, SeedableRng};
use rand_distr::{Distribution, StandardNormal};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [cells, seed, threads, mode] = args.as_slice() else {
        return Err("usage: neighbor_bench CELLS SEED THREADS exact|approximate|both".into());
    };
    let cells: usize = cells.parse()?;
    let seed: u64 = seed.parse()?;
    let threads: usize = threads.parse()?;
    let methods: &[NeighborMethod] = match mode.as_str() {
        "exact" => &[NeighborMethod::Exact],
        "approximate" => &[NeighborMethod::Approximate],
        "both" => &[NeighborMethod::Exact, NeighborMethod::Approximate],
        _ => return Err("mode must be exact, approximate or both".into()),
    };
    let dims = 20;
    let centers = 12;
    let mut rng = rand::rngs::StdRng::seed_from_u64(37);
    let centroids: Vec<f32> = (0..centers * dims)
        .map(|_| rng.random_range(-3.0..3.0))
        .collect();
    let values: Vec<f32> = (0..cells
        .checked_mul(dims)
        .ok_or("fixture dimensions overflow")?)
        .map(|i| {
            let delta: f32 = StandardNormal.sample(&mut rng);
            centroids[(i / dims % centers) * dims + i % dims] + 1.5 * delta
        })
        .collect();
    let mut reference = None;
    for &method in methods {
        let cfg = NeighborConfig {
            method,
            seed,
            ..NeighborConfig::default()
        };
        let (index_bytes, build_seconds, query_seconds, neighbors) =
            with_threads(Some(threads), || {
                let start = Instant::now();
                let index = NeighborIndex::build(&values, cells, dims, &cfg)?;
                let build_seconds = start.elapsed().as_secs_f64();
                let start = Instant::now();
                let neighbors = index.query_all()?;
                let query_seconds = start.elapsed().as_secs_f64();
                Ok((index.index_bytes(), build_seconds, query_seconds, neighbors))
            })?;
        let recall = if method == NeighborMethod::Approximate {
            reference
                .as_ref()
                .map(|exact: &kira_scg::neighbors::KnnGraph| {
                    let hits: usize = (0..cells)
                        .map(|row| {
                            neighbors
                                .row(row)
                                .0
                                .iter()
                                .filter(|id| exact.row(row).0.contains(id))
                                .count()
                        })
                        .sum();
                    hits as f64 / (cells * cfg.k) as f64
                })
        } else {
            None
        };
        println!(
            "{}",
            json!({
                "cells": cells, "dimensions": dims, "neighbors": cfg.k,
                "method": method, "seed": seed, "threads_requested": threads,
                "index_bytes": index_bytes, "build_seconds": build_seconds,
                "query_seconds": query_seconds, "recall_at_k": recall,
            })
        );
        if method == NeighborMethod::Exact && methods.len() > 1 {
            reference = Some(neighbors);
        }
    }
    Ok(())
}
