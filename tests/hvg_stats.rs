mod common;

use kira_scg::hvg::stats::gene_mean_variance;

#[test]
fn welford_matches_brute_force() {
    let triples = &[
        (0u32, 0u32, 1.0f32),
        (0, 2, 5.0),
        (1, 0, 2.0),
        (2, 2, 5.0),
        (3, 0, 3.0),
    ];
    let m = common::build_csc(4, 3, triples);
    let (means, vars) = gene_mean_variance(&m).unwrap();

    let expect_mean = [
        (1.0 + 2.0 + 0.0 + 3.0) / 4.0,
        0.0,
        (5.0 + 0.0 + 5.0 + 0.0) / 4.0,
    ];
    for g in 0..3 {
        assert!(
            (means[g] - expect_mean[g]).abs() < 1e-6,
            "gene {g}: got {} expected {}",
            means[g],
            expect_mean[g]
        );
    }

    let pop_var = |xs: &[f32]| {
        let n = xs.len() as f32;
        let m = xs.iter().sum::<f32>() / n;
        xs.iter().map(|x| (x - m) * (x - m)).sum::<f32>() / n
    };
    let expect_var = [
        pop_var(&[1.0, 2.0, 0.0, 3.0]),
        pop_var(&[0.0, 0.0, 0.0, 0.0]),
        pop_var(&[5.0, 0.0, 5.0, 0.0]),
    ];
    for g in 0..3 {
        assert!(
            (vars[g] - expect_var[g]).abs() < 1e-5,
            "gene {g}: got {} expected {}",
            vars[g],
            expect_var[g]
        );
    }
}

#[test]
fn all_zero_gene_yields_zero_stats() {
    let m = common::build_csc(3, 2, &[(0, 0, 1.0), (1, 0, 1.0), (2, 0, 1.0)]);
    let (means, vars) = gene_mean_variance(&m).unwrap();
    assert_eq!(means[1], 0.0);
    assert_eq!(vars[1], 0.0);
}

#[test]
fn kira_ranks_only_positive_residuals_with_tied_means() {
    let result =
        kira_scg::hvg::kira::run_kira_hvg(vec![2.0; 6], vec![1.0, 1.0, 1.0, 1.0, 16.0, 0.0], 6)
            .unwrap();
    assert_eq!(
        result.highly_variable,
        [false, false, false, false, true, false]
    );
    assert_eq!(result.highly_variable_rank, [-1, -1, -1, -1, 0, -1]);
}

#[test]
fn merged_moments_preserve_variance_near_a_large_offset() {
    use kira_scg::stats::Moments;

    let empty = Moments::default();
    assert_eq!(empty.mean(), None);
    assert_eq!(empty.population_variance(), None);
    assert_eq!(empty.sample_variance(), None);
    let mut left = empty;
    left.push(1e12 - 3.0);
    left.push(1e12 - 1.0);
    let mut right = empty;
    right.push(1e12 + 1.0);
    right.push(1e12 + 3.0);
    left.merge(right);
    assert_eq!(left.sum(), 4e12);
    assert_eq!(left.population_variance(), Some(5.0));
    assert_eq!(left.sample_variance(), Some(20.0 / 3.0));
    assert!(left.with_zeros(3).is_none());
}

#[test]
fn implicit_zeros_include_empty_and_highly_sparse_genes() {
    use kira_scg::stats::Moments;

    let all_zero = Moments::default().with_zeros(10_000).unwrap();
    assert_eq!(all_zero.count(), 10_000);
    assert_eq!(all_zero.sample_variance(), Some(0.0));

    let mut single = Moments::default();
    single.push(10_000.0);
    assert_eq!(single.sample_variance(), None);
    let sparse = single.with_zeros(10_000).unwrap();
    assert_eq!(sparse.sum(), 10_000.0);
    assert_eq!(sparse.mean(), Some(1.0));
    assert_eq!(sparse.population_variance(), Some(9_999.0));
}

#[test]
fn gene_index_borrows_canonical_values_in_cell_order() {
    use kira_scg::stats::GeneIndex;
    use kira_scg::types::{Cell, Dataset, Gene};

    let matrix = common::build_csc(4, 3, &[(0, 2, 8.0), (0, 0, 1.0), (3, 2, 4.0)]);
    let genes = (0..3)
        .map(|gene| Gene {
            id: format!("g{gene}").into(),
            name: format!("g{gene}").into(),
            kind: None,
            is_mito: false,
        })
        .collect();
    let cells = (0..4)
        .map(|cell| Cell {
            id: format!("c{cell}").into(),
        })
        .collect();
    let dataset = Dataset::new(matrix, genes, cells).unwrap();
    let index = GeneIndex::new(&dataset).unwrap();
    assert_eq!(index.positions(0), Some([(0, 0)].as_slice()));
    assert_eq!(index.positions(1), Some([].as_slice()));
    assert_eq!(
        index.values(2).unwrap().collect::<Vec<_>>(),
        [(0, 8.0), (3, 4.0)]
    );
    assert!(index.positions(usize::MAX).is_none());
}
