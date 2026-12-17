use kira_scg::neighbors::{Metric, NeighborConfig, NeighborMethod, search};
use rand::{RngExt, SeedableRng};

#[test]
fn exact_selection_distances_duplicates_zero_norm_and_self_policy() {
    let points = [1., 1., 0., 2., 1., 0., 3., 0., 0., 4., -1., 0., 5., 0., 1.];
    let cfg = NeighborConfig {
        k: 4,
        dimensions: vec![1, 2],
        metric: Metric::Cosine,
        block_size: 2,
        ..NeighborConfig::default()
    };
    let result = search(&points, 5, 3, &cfg).unwrap();
    assert_eq!(result.row(0), (&[1, 2, 4, 3][..], &[0., 1., 1., 2.][..]));
    assert_eq!(result.row(2), (&[0, 1, 3, 4][..], &[1.; 4][..]));
    assert_eq!(result.row(4), (&[0, 1, 2, 3][..], &[1.; 4][..]));
    let self_only = search(
        &points,
        5,
        3,
        &NeighborConfig {
            k: 1,
            include_self: true,
            ..cfg.clone()
        },
    )
    .unwrap();
    assert_eq!(self_only.indices(), &[0, 1, 2, 3, 4]);
    assert!(
        search(
            &points,
            5,
            3,
            &NeighborConfig {
                memory_budget_bytes: 1,
                ..cfg
            }
        )
        .is_err()
    );
}

#[test]
fn exact_distances_match_hand_values() {
    let points = [0., 0., 3., 4., 0., -4.];
    for (metric, distances) in [
        (Metric::Euclidean, [4., 5.]),
        (Metric::SquaredEuclidean, [16., 25.]),
        (Metric::Manhattan, [4., 7.]),
    ] {
        let graph = search(
            &points,
            3,
            2,
            &NeighborConfig {
                k: 2,
                metric,
                ..NeighborConfig::default()
            },
        )
        .unwrap();
        assert_eq!(graph.row(0), (&[2, 1][..], distances.as_slice()));
    }
    let graph = search(
        &points,
        3,
        2,
        &NeighborConfig {
            k: 2,
            metric: Metric::Euclidean,
            l2_normalize: true,
            ..NeighborConfig::default()
        },
    )
    .unwrap();
    assert_eq!(graph.row(0), (&[1, 2][..], &[1., 1.][..]));
}

#[test]
fn seeded_hnsw_has_high_recall_against_exact_on_clustered_points() {
    let mut rng = rand::rngs::StdRng::seed_from_u64(71);
    let (n, dim) = (700, 12);
    let points: Vec<f32> = (0..n * dim)
        .map(|i| ((i / dim) % 7) as f32 * 1.6 + rng.random_range(-1.0..1.0))
        .collect();
    let mut cfg = NeighborConfig {
        k: 12,
        ..NeighborConfig::default()
    };
    let exact = search(&points, n, dim, &cfg).unwrap();
    cfg.method = NeighborMethod::Approximate;
    let approx = search(&points, n, dim, &cfg).unwrap();
    let again = search(&points, n, dim, &cfg).unwrap();
    assert_eq!(approx.indices(), again.indices());
    assert_eq!(approx.distances(), again.distances());
    let recovered: usize = (0..n)
        .map(|row| {
            approx
                .row(row)
                .0
                .iter()
                .filter(|id| exact.row(row).0.contains(id))
                .count()
        })
        .sum();
    let recall = recovered as f64 / exact.indices().len() as f64;
    eprintln!(
        "HNSW recall@{} on {} generated cells = {recall:.6}",
        cfg.k, n
    );
    assert!(recall >= 0.95);
}

#[cfg(feature = "threads")]
#[test]
fn exact_is_independent_of_thread_count_and_query_block_size() {
    let data: Vec<_> = (0..400).map(|i| (i as f32).cos()).collect();
    let mut config = NeighborConfig {
        k: 10,
        block_size: 1,
        ..NeighborConfig::default()
    };
    let one = kira_scg::pipeline::with_threads(Some(1), || search(&data, 100, 4, &config)).unwrap();
    config.block_size = 8;
    let four =
        kira_scg::pipeline::with_threads(Some(4), || search(&data, 100, 4, &config)).unwrap();
    assert_eq!(one.indices(), four.indices());
    assert_eq!(one.distances(), four.distances());
}

#[test]
fn saved_hnsw_index_matches_searched_distances_and_rejects_corruption() {
    use kira_scg::neighbors::NeighborIndex;
    let data: Vec<f32> = (0..400).map(|i| (i as f32).cos()).collect();
    let cfg = NeighborConfig {
        k: 6,
        method: NeighborMethod::Approximate,
        ..NeighborConfig::default()
    };
    let path = std::env::temp_dir().join(format!("kira-scg-graph-{}.hnsw", std::process::id()));
    struct DeleteOnDrop(std::path::PathBuf);
    impl Drop for DeleteOnDrop {
        fn drop(&mut self) {
            drop(std::fs::remove_file(&self.0));
        }
    }
    let _cleanup = DeleteOnDrop(path.clone());
    let original = NeighborIndex::build(&data, 100, 4, &cfg).unwrap();
    original.save(&path).unwrap();
    let loaded = NeighborIndex::load(&path, &data, 100, 4, &cfg).unwrap();
    let expected = original.query_all().unwrap();
    let got = loaded.query_all().unwrap();
    assert_eq!(expected.indices(), got.indices());
    assert_eq!(expected.distances(), got.distances());
    let mut different = data;
    different.swap(0, 4);
    assert!(NeighborIndex::load(&path, &different, 100, 4, &cfg).is_err());
    let mut saved = std::fs::read(&path).unwrap();
    *saved.last_mut().unwrap() ^= 1;
    std::fs::write(&path, saved).unwrap();
    assert!(NeighborIndex::load(&path, &different, 100, 4, &cfg).is_err());
    different.swap(0, 4);
    assert!(NeighborIndex::load(&path, &different, 100, 4, &cfg).is_err());
}
