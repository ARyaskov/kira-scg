use kira_scg::embedding::{
    Initialization,
    tsne::{self, TsneConfig, TsneMethod},
    umap::{self, UmapConfig},
};
use kira_scg::graph::WeightedGraph;
use kira_scg::neighbors::{KnnGraph, Metric, NeighborConfig};

#[test]
fn fuzzy_union_and_intersection_include_only_the_expected_edges() {
    // At k=2 the sole non-self neighbor has membership one. The first
    // pair is reciprocal, while the third node only lists the first.
    let knn = KnnGraph::new(
        3,
        2,
        vec![0, 1, 1, 0, 2, 0],
        vec![0.0, 1.0, 0.0, 1.0, 0.0, 2.0],
        Metric::Euclidean,
    )
    .unwrap();
    let mut config = UmapConfig {
        n_neighbors: 2,
        ..UmapConfig::default()
    };
    let union = umap::fuzzy_graph(&knn, &config).unwrap();
    assert_eq!(union.graph.offsets(), &[0, 2, 3, 4]);
    assert_eq!(union.graph.indices(), &[1, 2, 0, 0]);
    assert_eq!(union.graph.weights(), &[1.0; 4]);
    assert_eq!(union.rho, vec![1.0, 1.0, 2.0]);
    config.set_op_mix_ratio = 0.0;
    let intersection = umap::fuzzy_graph(&knn, &config).unwrap();
    assert_eq!(intersection.graph.offsets(), &[0, 1, 2, 2]);
    assert_eq!(intersection.graph.indices(), &[1, 0]);
    config.set_op_mix_ratio = 0.25;
    let mixture = umap::fuzzy_graph(&knn, &config).unwrap();
    assert_eq!(mixture.graph.weights(), &[1.0, 0.25, 1.0, 0.25]);
}

#[test]
fn smooth_knn_recovers_the_implied_bandwidth_with_and_without_self() {
    let without_self = KnnGraph::new(
        4,
        2,
        vec![1, 2, 0, 3, 0, 3, 1, 2],
        vec![1.0, 3.0, 1.0, 3.0, 1.0, 3.0, 1.0, 3.0],
        Metric::Euclidean,
    )
    .unwrap();
    let with_self = KnnGraph::new(
        4,
        3,
        vec![0, 1, 2, 1, 0, 3, 2, 0, 3, 3, 1, 2],
        vec![0.0, 1.0, 3.0, 0.0, 1.0, 3.0, 0.0, 1.0, 3.0, 0.0, 1.0, 3.0],
        Metric::Euclidean,
    )
    .unwrap();
    let config = UmapConfig {
        n_neighbors: 3,
        ..UmapConfig::default()
    };
    let result = umap::fuzzy_graph(&without_self, &config).unwrap();
    let with_self = umap::fuzzy_graph(&with_self, &config).unwrap();
    assert_eq!(result.graph.indices(), with_self.graph.indices());
    assert_eq!(result.graph.weights(), with_self.graph.weights());
    let expected_sigma = -2.0 / (3.0_f64.log2() - 1.0).ln();
    for (&rho, &sigma) in result.rho.iter().zip(&result.sigma) {
        assert_eq!(rho, 1.0);
        assert!((sigma - expected_sigma).abs() < 1e-5);
    }
}

#[test]
fn umap_curve_matches_reference_values_and_scales_with_spread() {
    // SciPy curve_fit on 300 evenly spaced distances in [0, 3].
    let (a, b) = umap::curve_parameters(0.1, 1.0).unwrap();
    assert!((a - 1.576_943_46).abs() < 1e-5, "{a}");
    assert!((b - 0.895_060_88).abs() < 1e-5, "{b}");
    let (scaled_a, scaled_b) = umap::curve_parameters(0.2, 2.0).unwrap();
    assert!((scaled_a * 2.0_f64.powf(2.0 * b) - a).abs() < 1e-12);
    assert!((scaled_b - b).abs() < 1e-12);
}

#[test]
fn umap_supports_duplicate_points_disconnected_graphs_and_three_dimensions() {
    let config = UmapConfig {
        n_neighbors: 3,
        n_components: 3,
        n_epochs: 50,
        ..UmapConfig::default()
    };
    let points = [0.0, 0.0, 0.0, 0.0, 3.0, 4.0, 9.0, 9.0];
    let fit = || {
        umap::fit_points(
            &points,
            4,
            2,
            &NeighborConfig::default(),
            &config,
            Initialization::Spectral,
        )
        .unwrap()
    };
    let first = fit();
    assert_eq!(first.embedding.coordinates, fit().embedding.coordinates);
    assert_eq!(first.embedding.n_components, 3);
    assert_eq!(first.embedding.coordinates.len(), 12);
    assert!(first.embedding.coordinates.iter().all(|x| x.is_finite()));

    let disconnected = WeightedGraph::new(vec![0, 1, 2, 2], vec![1, 0], vec![1.0, 1.0]).unwrap();
    let result = umap::fit_graph(&disconnected, &config, Initialization::Spectral).unwrap();
    assert_eq!(result.n_cells, 3);
    assert!(result.coordinates.iter().all(|x| x.is_finite()));
    let asymmetric = WeightedGraph::new(vec![0, 1, 1], vec![1], vec![1.0]).unwrap();
    assert!(umap::fit_graph(&asymmetric, &config, Initialization::Random).is_err());
    let tiny_budget = UmapConfig {
        memory_budget_bytes: 1,
        ..config
    };
    assert!(umap::fit_graph(&disconnected, &tiny_budget, Initialization::Random).is_err());
}

fn fixture() -> Vec<f32> {
    (0..64)
        .flat_map(|i| {
            let c = (i / 16) as f32;
            let offset = i % 16;
            let u = (offset % 4) as f32;
            let v = (offset / 4) as f32;
            [c * 30.0 + u, c * 16.0 + v, u * 2.0 - v * 3.0]
        })
        .collect()
}

fn same_cluster_neighbor_fraction(coords: &[f32], dimensions: usize) -> f64 {
    let points: Vec<_> = coords.chunks_exact(dimensions).collect();
    let mut same = 0;
    for (i, query) in points.iter().enumerate() {
        let mut ordered: Vec<_> = points
            .iter()
            .enumerate()
            .filter(|&(j, _)| i != j)
            .map(|(j, row)| {
                (
                    j,
                    query
                        .iter()
                        .zip(*row)
                        .map(|(a, b)| (a - b).powi(2))
                        .sum::<f32>(),
                )
            })
            .collect();
        ordered.sort_unstable_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
        same += ordered[..5]
            .iter()
            .filter(|&&(j, _)| (j / 16) == (i / 16))
            .count();
    }
    same as f64 / (5 * points.len()) as f64
}

#[test]
fn exact_and_barnes_hut_tsne_keep_separated_groups_local() {
    let points = fixture();
    let config = TsneConfig {
        perplexity: 5.0,
        exaggeration_iters: 80,
        iterations: 850,
        learning_rate: 25.0,
        ..TsneConfig::default()
    };
    for method in [TsneMethod::Exact, TsneMethod::BarnesHut] {
        let config = TsneConfig {
            method,
            ..config.clone()
        };
        let fit = || tsne::fit(&points, 3, &config, Initialization::Random).unwrap();
        let output = fit();
        assert_eq!(output.coordinates, fit().coordinates);
        assert!(
            output.kl_divergence.unwrap() < 0.8,
            "{:?}",
            output.kl_divergence
        );
        assert!(same_cluster_neighbor_fraction(&output.coordinates, 2) > 0.95);
    }
    let tiny_budget = TsneConfig {
        memory_budget_bytes: 1,
        ..config
    };
    assert!(tsne::fit(&points, 3, &tiny_budget, Initialization::Random).is_err());
}
