use kira_scg::{
    clustering::{ClusterMethod, ClusteringConfig, Objective, cluster, modularity},
    graph::WeightedGraph,
};
fn triangles() -> WeightedGraph {
    WeightedGraph::new(
        vec![0, 2, 4, 7, 10, 12, 14, 14],
        vec![1, 2, 0, 2, 0, 1, 3, 2, 4, 5, 3, 5, 3, 4],
        vec![1., 1., 1., 1., 1., 1., 0.25, 0.25, 1., 1., 1., 1., 1., 1.],
    )
    .unwrap()
}

#[test]
fn clustering_finds_two_weighted_communities_and_preserves_isolate() {
    let graph = triangles();
    let expected_modularity = 12. / 12.5 - 0.5;
    for method in [ClusterMethod::Louvain, ClusterMethod::Leiden] {
        for objective in [Objective::Modularity, Objective::ConstantPotts] {
            let result = cluster(
                &graph,
                &ClusteringConfig {
                    method,
                    objective,
                    random_starts: 5,
                    resolution: if objective == Objective::Modularity {
                        1.
                    } else {
                        0.5
                    },
                    ..ClusteringConfig::default()
                },
                None,
            )
            .unwrap();
            assert_eq!(&result.memberships, &[0, 0, 0, 1, 1, 1, 2]);
            assert_eq!(&result.cluster_sizes, &[3, 3, 1]);
            if objective == Objective::Modularity {
                assert!((result.modularity - expected_modularity).abs() < 1e-12);
                assert_eq!(
                    result.modularity,
                    modularity(&graph, &result.memberships, 1.).unwrap()
                );
            } else {
                assert_eq!(result.objective_value, 3.);
            }
        }
    }
}

#[test]
fn leiden_splits_disconnected_initial_groups_even_at_zero_resolution() {
    let graph = WeightedGraph::new(
        vec![0, 2, 3, 4, 6, 6],
        vec![0, 1, 0, 3, 2, 3],
        vec![7., 1., 1., 2., 2., 5.],
    )
    .unwrap();
    let cfg = ClusteringConfig {
        method: ClusterMethod::Leiden,
        resolution: 0.,
        ..ClusteringConfig::default()
    };
    let initial = [7; 5];
    let first = cluster(&graph, &cfg, Some(&initial)).unwrap();
    let second = cluster(&graph, &cfg, Some(&initial)).unwrap();
    assert_eq!(first.memberships, vec![0, 0, 1, 1, 2]);
    assert_eq!(first.memberships, second.memberships);
    assert_eq!(first.modularity, 1.);
    assert!(WeightedGraph::new(vec![0, 2], vec![0, 0], vec![1., 1.]).is_err());
    assert!(WeightedGraph::new(vec![0, 1], vec![1], vec![1.]).is_err());
}

#[test]
fn louvain_final_partition_passes_independent_single_move_oracle() {
    let graph = triangles();
    let config = ClusteringConfig::default();
    let result = cluster(&graph, &config, Some(&[10, 10, 20, 20, 30, 30, 10])).unwrap();
    let oracle = |labels: &[u32]| {
        let degree: Vec<f64> = (0..7)
            .map(|i| graph.row(i).1.iter().map(|&w| f64::from(w)).sum())
            .collect();
        let total: f64 = degree.iter().sum();
        let mut score = 0.0;
        for i in 0..7 {
            for j in 0..7 {
                if labels[i] == labels[j] {
                    let (ids, weights) = graph.row(i);
                    let weight = ids
                        .binary_search(&(j as u32))
                        .ok()
                        .map_or(0., |p| f64::from(weights[p]));
                    score += (weight - config.resolution * degree[i] * degree[j] / total) / total;
                }
            }
        }
        score
    };
    let attained = oracle(&result.memberships);
    assert!((attained - result.modularity).abs() < 1e-12);
    for row in 0..7 {
        for label in 0..=result.cluster_sizes.len() as u32 {
            let mut moved = result.memberships.clone();
            moved[row] = label;
            assert!(oracle(&moved) <= attained + 1e-12);
        }
    }
}
