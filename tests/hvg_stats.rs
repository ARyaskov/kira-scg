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
