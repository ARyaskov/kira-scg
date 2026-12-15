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
fn kira_evaluates_equal_mean_genes_against_the_same_trend() {
    use kira_scg::hvg::kira::run_kira_hvg;

    let variances = [2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 4.0, 4.0, 4.0, 4.0];
    let first = run_kira_hvg(vec![1.0; 10], variances.to_vec(), 10).unwrap();
    let second = run_kira_hvg(
        vec![1.0; 10],
        variances
            .iter()
            .copied()
            .skip(1)
            .chain([variances[0]])
            .collect(),
        10,
    )
    .unwrap();
    let first_residuals = first.residuals.unwrap();
    let second_residuals = second.residuals.unwrap();
    assert!((f64::from(first_residuals[0]) - 2.0f64.ln() / 10.0).abs() < 1e-8);
    for gene in 0..10 {
        let permuted_gene = (gene + 9) % 10;
        assert_eq!(first_residuals[gene], second_residuals[permuted_gene]);
        assert_eq!(
            first.highly_variable[gene],
            second.highly_variable[permuted_gene]
        );
    }
}

#[test]
fn legacy_dispersion_omits_constant_and_undetected_genes() {
    use kira_scg::hvg::scanpy::run_scanpy_hvg;

    let only_constants = run_scanpy_hvg(vec![1.0, 2.0, 0.0], vec![0.0; 3], 3, 2).unwrap();
    assert_eq!(only_constants.highly_variable, [false, false, false]);
    let variable = run_scanpy_hvg(vec![1.0, 1.0, 0.0], vec![0.0, 1.0, 0.0], 3, 2).unwrap();
    assert_eq!(variable.highly_variable, [false, true, false]);
    assert_eq!(variable.highly_variable_rank, [-1, 0, -1]);
    let scores = variable.zscores.unwrap();
    assert!(scores[0].is_nan() && scores[2].is_nan());
    assert_eq!(scores[1], 0.0);
}

#[test]
fn seurat_v3_raw_counts_uses_zero_observations_and_sample_variance() {
    use kira_scg::hvg::{HVGMode, run_dataset_hvg};
    use kira_scg::types::{Cell, CscInput, Dataset, Gene};

    let dataset = Dataset::new_integer(
        CscInput {
            n_cells: 3,
            n_genes: 2,
            col_ptr: vec![0, 1, 2, 4],
            row_idx: vec![1, 1, 0, 1],
            values: vec![1, 1, 4, 1],
        },
        ["variable", "constant"]
            .into_iter()
            .map(|id| Gene {
                id: id.into(),
                name: id.into(),
                kind: None,
                is_mito: false,
            })
            .collect(),
        ["a", "b", "c"]
            .into_iter()
            .map(|id| Cell { id: id.into() })
            .collect(),
    )
    .unwrap();
    let result = run_dataset_hvg(&dataset, HVGMode::SeuratV3, 2, 0, None).unwrap();
    assert_eq!(result.highly_variable, [true, false]);
    assert_eq!(result.means, [4.0 / 3.0, 1.0]);
    assert_eq!(result.variances, [16.0 / 3.0, 0.0]);
    assert_eq!(result.variances_norm.unwrap(), [1.0, 0.0]);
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

#[test]
fn seurat_vst_retains_input_order_at_a_tied_cutoff() {
    use kira_scg::hvg::{HVGMode, run_dataset_hvg};
    use kira_scg::types::{Cell, CscInput, Dataset, Gene};
    let dataset = Dataset::new_integer(
        CscInput {
            n_cells: 3,
            n_genes: 2,
            col_ptr: vec![0, 1, 2, 4],
            row_idx: vec![0, 1, 0, 1],
            values: vec![1, 1, 2, 2],
        },
        ["z", "a"]
            .into_iter()
            .map(|id| Gene {
                id: id.into(),
                name: id.into(),
                kind: None,
                is_mito: false,
            })
            .collect(),
        ["x", "y", "z"]
            .into_iter()
            .map(|id| Cell { id: id.into() })
            .collect(),
    )
    .unwrap();
    for (mode, expected) in [
        (HVGMode::SeuratVst, [true, false]),
        (HVGMode::SeuratV3, [false, true]),
    ] {
        let result = run_dataset_hvg(&dataset, mode, 1, 0, None).unwrap();
        assert_eq!(result.highly_variable, expected);
    }
}
