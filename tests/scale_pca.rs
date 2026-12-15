use faer::{Mat, Par};
use kira_scg::Matrix;
use kira_scg::pca::{LinearOperator, OperatorPcaConfig, PCAConfig, run_operator_pca};
use kira_scg::scale::{
    Covariate, MissingCovariates, RegressedExpression, RegressionConfig, ScaledExpression,
    ScalingConfig,
};

const BUDGET: usize = 1 << 20;

fn matrix() -> Matrix {
    Matrix::try_from_csc(
        6,
        4,
        vec![0, 2, 5, 7, 9, 12, 14],
        vec![1, 3, 0, 1, 3, 1, 3, 1, 2, 0, 1, 3, 0, 1],
        vec![1., 2., 4., 1., 1., 1., 2., 1., 6., 1., 1., 4., 1., 1.],
    )
    .unwrap()
}

fn close(a: f64, b: f64, tolerance: f64) {
    assert!(
        (a - b).abs() <= tolerance,
        "observed {a}, expected {b}, tolerance {tolerance}"
    );
}

fn products_match_dense(op: &impl LinearOperator, width: usize) {
    let dense = op.block(0..op.nrows(), 0..op.ncols(), BUDGET).unwrap();
    let right = Mat::from_fn(op.ncols(), width, |i, j| {
        (i as f64 + 1.0) * (j as f64 - 0.8)
    });
    let right_t = Mat::from_fn(op.nrows(), width, |i, j| {
        (i as f64 + 0.1) * (j as f64 - 0.7)
    });
    let forward = op.multiply(&right, Par::Seq).unwrap();
    let transpose = op.transpose_multiply(&right_t, Par::Seq).unwrap();
    for row in 0..op.nrows() {
        for col in 0..width {
            close(
                forward[(row, col)],
                (0..op.ncols())
                    .map(|k| dense[(row, k)] * right[(k, col)])
                    .sum(),
                1e-10,
            );
        }
    }
    for row in 0..op.ncols() {
        for col in 0..width {
            close(
                transpose[(row, col)],
                (0..op.nrows())
                    .map(|k| dense[(k, row)] * right_t[(k, col)])
                    .sum(),
                1e-10,
            );
        }
    }
    close(
        op.sum_squares(),
        dense
            .col_iter()
            .map(|column| column.iter().map(|x| x * x).sum::<f64>())
            .sum(),
        1e-12,
    );
}

#[test]
fn clipping_updates_implicit_zero_and_sparse_corrections() {
    let matrix = matrix();
    let genes = [2, 0, 1, 3];
    for clip_max in [Some(0.8), Some(-0.5), None] {
        let scaled = ScaledExpression::new(
            &matrix,
            &genes,
            ScalingConfig {
                clip_max,
                ..Default::default()
            },
        )
        .unwrap();
        products_match_dense(&scaled, 2);
        products_match_dense(&scaled, 7);
        let feature = scaled.feature(0, BUDGET).unwrap();
        close(
            feature[0],
            (-1.0 / 6.0f64.sqrt()).min(clip_max.unwrap_or(f64::INFINITY)),
            1e-12,
        );
        close(
            feature[3],
            (5.0 / 6.0f64.sqrt()).min(clip_max.unwrap_or(f64::INFINITY)),
            1e-12,
        );
        close(scaled.parameters()[0].sample_variance, 6.0, 1e-12);
        assert!(scaled.block(0..6, 0..4, 1).is_err());
        assert!(scaled.block(0..7, 0..4, BUDGET).is_err());
        assert!(scaled.feature(4, BUDGET).is_err());
        assert!(scaled.multiply(&Mat::zeros(5, 2), Par::Seq).is_err());
    }
    assert!(ScaledExpression::new(&matrix, &[3, 3], ScalingConfig::default()).is_err());
}

#[test]
fn all_scaling_modes_and_degenerate_axes() {
    let matrix = matrix();
    for (center, scale) in [(false, false), (false, true), (true, false), (true, true)] {
        let scaled = ScaledExpression::new(
            &matrix,
            &[2],
            ScalingConfig {
                center,
                scale,
                clip_max: None,
            },
        )
        .unwrap();
        let values = scaled.feature(0, BUDGET).unwrap();
        let divisor = match (center, scale) {
            (true, true) => 6.0f64.sqrt(),
            (false, true) => 36.0f64.sqrt() / 5.0f64.sqrt(),
            _ => 1.0,
        };
        let baseline = if center { -1.0 } else { 0.0 };
        close(values[0], baseline / divisor, 1e-12);
        close(values[3], (6.0 + baseline) / divisor, 1e-12);
    }
    let one = Matrix::try_from_csc(1, 1, vec![0, 1], vec![0], vec![4.]).unwrap();
    let centered = ScaledExpression::new(&one, &[0], ScalingConfig::default()).unwrap();
    assert_eq!(centered.feature(0, BUDGET).unwrap(), [0.0]);
    let empty = ScaledExpression::new(&matrix, &[], ScalingConfig::default()).unwrap();
    assert_eq!(
        empty.multiply(&Mat::zeros(0, 3), Par::Seq).unwrap().nrows(),
        6
    );
    let tiny = Matrix::try_from_csc(3, 1, vec![0, 1, 1, 1], vec![0], vec![1e-30]).unwrap();
    let scaled = ScaledExpression::new(&tiny, &[0], ScalingConfig::default()).unwrap();
    close(
        scaled.feature(0, BUDGET).unwrap()[0],
        2.0 / 3.0f64.sqrt(),
        1e-12,
    );
}

#[test]
fn regression_matches_rank_deficient_numpy_lstsq() {
    let matrix = matrix();
    let genes = [0, 1, 2, 3];
    let covariates = [
        Covariate::Numeric {
            name: "index",
            values: &[0., 1., 2., 3., 4., 5.],
        },
        Covariate::Numeric {
            name: "duplicate",
            values: &[0., 3., 6., 9., 12., 15.],
        },
        Covariate::Categorical {
            name: "batch",
            codes: &[7, 7, 7, 40, 40, 40],
        },
    ];
    let config = RegressionConfig {
        standardize_numeric: true,
        ..Default::default()
    };
    let expected: [[f64; 6]; 4] = [
        [
            -13. / 12.,
            8. / 3.,
            -19. / 12.,
            -5. / 12.,
            1. / 3.,
            1. / 12.,
        ],
        [0.; 6],
        [-1.5, 0., 1.5, 2.5, -2., -0.5],
        [1. / 3., -2. / 3., 1. / 3., -4. / 3., 8. / 3., -4. / 3.],
    ];
    for (scale, clip_max) in [(false, None), (true, None), (true, Some(0.8))] {
        let operator = RegressedExpression::new(
            &matrix,
            &genes,
            &covariates,
            ScalingConfig {
                center: scale,
                scale,
                clip_max,
            },
            config,
        )
        .unwrap();
        assert_eq!(operator.diagnostics().effective_rank, 3);
        assert_eq!(operator.diagnostics().encoded_columns.len(), 4);
        let dense = operator.block(0..6, 0..4, BUDGET).unwrap();
        for (g, reference) in expected.iter().enumerate() {
            let sample_var = reference.iter().map(|v| v * v).sum::<f64>() / 5.0;
            close(
                operator.diagnostics().residual_sample_variance[g],
                sample_var,
                1e-12,
            );
            for (c, &raw) in reference.iter().enumerate() {
                let z = if scale && sample_var > 0.0 {
                    raw / sample_var.sqrt()
                } else {
                    raw
                };
                let z = clip_max.map_or(z, |b| z.min(b));
                close(dense[(c, g)], z, 1e-10);
            }
        }
        products_match_dense(&operator, 7);
    }

    let missing = [Covariate::Numeric {
        name: "incomplete",
        values: &[0., 1., f64::NAN, 3., 4., 5.],
    }];
    let scale = ScalingConfig::default();
    assert!(RegressedExpression::new(&matrix, &genes, &missing, scale, config).is_err());
    let excluded = RegressedExpression::new(
        &matrix,
        &genes,
        &missing,
        scale,
        RegressionConfig {
            missing: MissingCovariates::DropCovariate,
            ..config
        },
    )
    .unwrap();
    assert_eq!(excluded.diagnostics().excluded_covariates, ["incomplete"]);
    let imputed = RegressedExpression::new(
        &matrix,
        &genes,
        &missing,
        scale,
        RegressionConfig {
            missing: MissingCovariates::Impute,
            ..config
        },
    )
    .unwrap();
    assert_eq!(imputed.diagnostics().effective_rank, 2);
    assert!(
        RegressedExpression::new(
            &matrix,
            &genes,
            &covariates,
            scale,
            RegressionConfig {
                memory_budget_bytes: 0,
                ..config
            }
        )
        .is_err()
    );
}

#[test]
fn exact_and_randomized_pca_match_numpy_singular_values_and_subspace() {
    let matrix = matrix();
    let genes = [2, 0, 3];
    let scaled = ScaledExpression::new(
        &matrix,
        &genes,
        ScalingConfig {
            clip_max: Some(0.8),
            ..Default::default()
        },
    )
    .unwrap();
    let config = OperatorPcaConfig {
        pca: PCAConfig {
            components: 3,
            oversample: 2,
            power_iters: 1,
        },
        seed: 420,
        exact: true,
        weight_scores: false,
        memory_budget_bytes: BUDGET,
    };
    let exact = run_operator_pca(&scaled, &genes, config).unwrap();
    let random = run_operator_pca(
        &scaled,
        &genes,
        OperatorPcaConfig {
            exact: false,
            weight_scores: true,
            ..config
        },
    )
    .unwrap();
    assert_eq!(random.pca.genes, genes);
    let singular = [1.82188162, 1.41037474, 0.98870243];
    let first_loading = [-0.42564724, 0.06191910, 0.90276822];
    for (i, &expected) in singular.iter().enumerate() {
        close(exact.singular_values[i], expected, 1e-8);
        close(random.singular_values[i], expected, 1e-8);
        close(
            f64::from(exact.pca.explained_variance[i]),
            expected * expected / 5.0,
            1e-7,
        );
        let norm = |scores: &[f32]| {
            (0..6)
                .map(|cell| f64::from(scores[cell * 3 + i]).powi(2))
                .sum::<f64>()
                .sqrt()
        };
        close(norm(&exact.pca.scores), 1.0, 1e-7);
        close(norm(&random.pca.scores), expected, 1e-7);
    }
    for result in [&exact, &random] {
        let dot = result
            .pca
            .components
            .iter()
            .zip(first_loading)
            .map(|(&x, y)| f64::from(x) * y)
            .sum::<f64>();
        close(dot.abs(), 1.0, 1e-7);
        close(result.cumulative_explained_variance[2], 1.0, 1e-12);
        assert_eq!(result.diagnostics.retained_numerical_rank, 3);
        assert!(result.diagnostics.relative_reconstruction_error < 4e-8);
        assert!(result.diagnostics.max_loading_orthogonality_error < 1e-7);
        let (positive, negative) = result.top_genes(0, 2).unwrap();
        assert!([positive[0], negative[0]].contains(&3));
    }
    assert!(
        run_operator_pca(
            &scaled,
            &genes,
            OperatorPcaConfig {
                memory_budget_bytes: 1,
                ..config
            }
        )
        .is_err()
    );
}

#[test]
fn centering_preserves_small_variation_at_large_offset() {
    let cells = 20_000;
    let mut values = vec![100_000_000.0; cells];
    values[0] += 8.0;
    let matrix = Matrix::try_from_csc(
        cells,
        1,
        (0..=cells as u64).collect(),
        vec![0; cells],
        values,
    )
    .unwrap();
    let expression = ScaledExpression::new(
        &matrix,
        &[0],
        ScalingConfig {
            center: true,
            scale: false,
            clip_max: None,
        },
    )
    .unwrap();
    close(
        expression.sum_squares(),
        64.0 * (1.0 - 1.0 / cells as f64),
        1e-4,
    );
}

#[test]
fn krylov_projection_improves_clustered_spectrum_and_respects_budget() {
    // Singular values of a positive diagonal matrix are its diagonal.
    let n = 64;
    let input = Matrix::try_from_csc(
        n,
        n,
        (0..=n as u64).collect(),
        (0..n as u32).collect(),
        (0..n).map(|i| (n - i) as f32).collect(),
    )
    .unwrap();
    let genes = (0..n).collect::<Vec<_>>();
    let op = ScaledExpression::new(
        &input,
        &genes,
        ScalingConfig {
            center: false,
            scale: false,
            clip_max: None,
        },
    )
    .unwrap();
    let plan = OperatorPcaConfig {
        pca: PCAConfig {
            components: 4,
            oversample: 4,
            power_iters: 3,
        },
        seed: 7,
        exact: false,
        weight_scores: true,
        memory_budget_bytes: BUDGET,
    };
    let last = run_operator_pca(&op, &genes, plan).unwrap();
    let expanded = kira_scg::pca::run_krylov_pca(&op, &genes, plan).unwrap();
    assert_eq!(expanded.diagnostics.sketch_columns, 32);
    assert!(
        expanded.diagnostics.relative_reconstruction_error
            < last.diagnostics.relative_reconstruction_error
    );
    for (i, (&a, &b)) in expanded
        .singular_values
        .iter()
        .zip(&last.singular_values)
        .enumerate()
    {
        assert!(a >= b - 1e-10 && a <= (n - i) as f64 + 1e-10);
    }
    let bounded = kira_scg::pca::run_krylov_pca(
        &op,
        &genes,
        OperatorPcaConfig {
            memory_budget_bytes: 100_000,
            ..plan
        },
    )
    .unwrap();
    assert_eq!(bounded.diagnostics.sketch_columns, 8);
    assert_eq!(bounded.pca.scores, last.pca.scores);
}
