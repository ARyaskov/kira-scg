use kira_scg::{
    graph::{KnnWeight, Symmetrization, knn_graph, snn, snn_with_diagnostics},
    neighbors::{KnnGraph, Metric},
};
#[test]
fn snn_matches_independent_set_oracle_and_keeps_boundary_edges() {
    let ids = vec![0, 1, 0, 1, 1, 3, 2, 3, 3, 4];
    let knn = KnnGraph::new(5, 2, ids.clone(), vec![0.; 10], Metric::Euclidean).unwrap();
    let (graph, pruned) = snn_with_diagnostics(&knn, 1. / 3., true, 4096).unwrap();
    assert_eq!(pruned, 0);
    for from in 0..5 {
        let (indices, weights) = graph.row(from);
        for to in 0..5 {
            let a = &ids[2 * from..2 * from + 2];
            let b = &ids[2 * to..2 * to + 2];
            let shared = a.iter().filter(|id| b.contains(id)).count();
            if shared == 0 {
                assert!(!indices.contains(&(to as u32)));
            } else {
                assert_eq!(
                    weights[indices.binary_search(&(to as u32)).unwrap()],
                    shared as f32 / (4 - shared) as f32
                );
            }
        }
    }
    assert!(graph.row(0).0.contains(&2));
    assert!(!knn.row(0).0.contains(&2));
    let (pruned_graph, pruned_edges) = snn_with_diagnostics(&knn, 0.34, false, 4096).unwrap();
    assert_eq!(pruned_edges, 10);
    assert_eq!(pruned_graph.indices(), &[1, 0]);
    assert_eq!(pruned_graph.diagnostics().isolated_nodes, 3);
    assert!(snn(&knn, 0., true, 48).is_err());

    let directed = knn_graph(&knn, Symmetrization::Directed, KnnWeight::Unit, false, 4096).unwrap();
    let union = knn_graph(&knn, Symmetrization::Union, KnnWeight::Unit, false, 4096).unwrap();
    let mutual = knn_graph(&knn, Symmetrization::Mutual, KnnWeight::Unit, false, 4096).unwrap();
    assert!(!directed.is_symmetric());
    assert!(union.is_symmetric());
    assert!(mutual.is_symmetric());
    assert_eq!(mutual.indices(), &[1, 0, 3, 2]);
    assert_eq!(union.diagnostics().undirected_edges, 4);
}
