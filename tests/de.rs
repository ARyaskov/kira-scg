mod common;

use kira_scg::de::{Contrasts, DifferentialExpression, EffectConfig, FoldChange};
use kira_scg::metadata::{Categorical, CellMetadata, Column};
use kira_scg::types::{Cell, Dataset, ExpressionScale, Gene};

fn fixture(scale: ExpressionScale) -> (Dataset, kira_scg::metadata::GroupAssignments) {
    let log_two = |v: f32| v.ln_1p() / std::f32::consts::LN_2;
    let matrix = common::build_csc(
        6,
        2,
        &[
            (0, 0, log_two(3.0)),
            (2, 0, log_two(1.0)),
            (4, 0, log_two(7.0)),
            (5, 0, log_two(1e9)),
        ],
    );
    let genes = (0..2)
        .map(|i| Gene {
            id: format!("g{i}").into(),
            name: format!("g{i}").into(),
            kind: None,
            is_mito: false,
        })
        .collect();
    let cells = (0..6)
        .map(|i| Cell {
            id: format!("c{i}").into(),
        })
        .collect();
    let dataset = Dataset::new_expression(matrix, genes, cells, scale).unwrap();
    let mut meta = CellMetadata::new(6);
    meta.insert(
        "cluster".into(),
        Column::Categorical(
            Categorical::new(
                vec!["A".into(), "B".into(), "C".into()],
                vec![0, 0, 1, 1, 2, -1],
                false,
            )
            .unwrap(),
        ),
    )
    .unwrap();
    let groups = meta.group_by(&["cluster"], 1).unwrap();
    (dataset, groups)
}

#[test]
fn effect_conventions_use_distinct_back_transforms_and_ignore_excluded_cells() {
    let (dataset, groups) = fixture(ExpressionScale::Log1pNormalized {
        scale_factor: None,
        log_base: 2.0,
    });
    let analysis = DifferentialExpression::new(&dataset, &groups).unwrap();
    for (convention, expected) in [
        (FoldChange::Scanpy, (2.0 / 2f64.sqrt()).log2()),
        (FoldChange::Seurat, 1.0),
    ] {
        analysis
            .for_each_gene(
                Contrasts::Pairwise {
                    group: 0,
                    reference: 1,
                },
                Some(EffectConfig {
                    convention,
                    pseudocount: 1.0,
                }),
                |gene, effects| {
                    let effect = effects[0];
                    if gene == 0 {
                        assert_eq!(effect.group.size, 2);
                        assert_eq!(effect.group.expressing, 1);
                        assert_eq!(effect.group.detected_fraction, 0.5);
                        assert_eq!(effect.group.mean, 1.0);
                        assert_eq!(effect.group.sample_variance, Some(2.0));
                        assert!((effect.log2_fold_change.unwrap() - expected).abs() < 1e-12);
                    } else {
                        assert_eq!(effect.log2_fold_change, Some(0.0));
                    }
                    Ok(())
                },
            )
            .unwrap();
    }
    analysis
        .for_each_gene(Contrasts::AllVsRest, None, |gene, effects| {
            assert_eq!(effects.len(), 3);
            if gene == 0 {
                assert_eq!(effects[0].reference.size, 3);
                assert_eq!(effects[0].reference.expressing, 2);
                assert!((effects[0].reference.mean - 4.0 / 3.0).abs() < 1e-12);
                assert!((effects[0].reference.sample_variance.unwrap() - 7.0 / 3.0).abs() < 1e-12);
                assert_eq!(effects[2].group.sample_variance, None);
                assert_eq!(effects[2].reference.mean, 0.75);
            }
            assert!(effects.iter().all(|row| row.log2_fold_change.is_none()));
            Ok(())
        })
        .unwrap();
}

#[test]
fn fold_change_requires_a_valid_scale_and_pseudocount() {
    let (dataset, groups) = fixture(ExpressionScale::Unknown);
    let analysis = DifferentialExpression::new(&dataset, &groups).unwrap();
    assert!(
        analysis
            .for_each_gene(
                Contrasts::AllVsRest,
                Some(EffectConfig {
                    convention: FoldChange::Scanpy,
                    pseudocount: 1.0
                }),
                |_, _| unreachable!(),
            )
            .is_err()
    );
    let (dataset, groups) = fixture(ExpressionScale::RawRealCounts);
    let analysis = DifferentialExpression::new(&dataset, &groups).unwrap();
    assert!(
        analysis
            .for_each_gene(
                Contrasts::AllVsRest,
                Some(EffectConfig {
                    convention: FoldChange::Scanpy,
                    pseudocount: 0.0
                }),
                |_, _| unreachable!(),
            )
            .is_err()
    );
}

fn summarize(values: &[f64]) -> kira_scg::de::GroupStatistics {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let expressing = values.iter().filter(|&&value| value != 0.0).count();
    kira_scg::de::GroupStatistics {
        size: values.len(),
        expressing,
        mean,
        sample_variance: (values.len() >= 2)
            .then(|| values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0)),
        detected_fraction: expressing as f64 / n,
    }
}

#[test]
fn welch_matches_scipy_for_unequal_size_and_extreme_tails() {
    use kira_scg::de::{Alternative, TestStatus, welch};

    let a = summarize(&[0.0, 2.0, 3.0, 8.0, 0.0]);
    let b = summarize(&[0.0, 1.0, 0.0, 0.0, 4.0, 2.0, 0.0]);
    for (alternative, expected) in [
        (Alternative::TwoSided, 0.3553519230868199),
        (Alternative::Greater, 0.17767596154340995),
        (Alternative::Less, 0.8223240384565901),
    ] {
        let result = welch(a, b, alternative);
        assert_eq!(result.status, TestStatus::Ok);
        assert!((result.statistic.unwrap() - 1.0132807942097979).abs() < 1e-12);
        assert!((result.degrees_of_freedom.unwrap() - 5.246530469355605).abs() < 1e-12);
        assert!((result.p_value.unwrap() - expected).abs() < 1e-12);
    }
    let a = summarize(
        &(0..60)
            .map(|i| 50.0 + f64::from(i) / 59.0)
            .collect::<Vec<_>>(),
    );
    let b = summarize(
        &(0..50)
            .map(|i| 0.1 * f64::from(i) / 49.0)
            .collect::<Vec<_>>(),
    );
    let result = welch(a, b, Alternative::TwoSided);
    assert_eq!(result.status, TestStatus::Ok);
    assert!((result.p_value.unwrap() / 2.575886831998865e-136 - 1.0).abs() < 1e-10);
}

#[test]
fn welch_reports_undefined_or_invalid_inputs() {
    use kira_scg::de::{Alternative, TestStatus, welch};

    let constant = summarize(&[2.0, 2.0]);
    let single = summarize(&[3.0]);
    let zero = summarize(&[0.0, 0.0]);
    let expressed = summarize(&[0.0, 2.0, 3.0, 0.0]);
    assert_eq!(
        welch(single, zero, Alternative::TwoSided).status,
        TestStatus::InsufficientObservations
    );
    for group in [constant, zero] {
        let result = welch(group, zero, Alternative::TwoSided);
        assert_eq!(result.status, TestStatus::ZeroVariance);
        assert_eq!(result.p_value, None);
    }
    assert_eq!(
        welch(constant, expressed, Alternative::TwoSided).status,
        TestStatus::Ok
    );
    let mut invalid = expressed;
    invalid.sample_variance = Some(f64::NAN);
    assert_eq!(
        welch(constant, invalid, Alternative::TwoSided).status,
        TestStatus::InvalidInput
    );
}

#[test]
fn wilcoxon_matches_scipy_with_negatives_zeros_and_ties() {
    use kira_scg::de::{Alternative, TestStatus, WilcoxonOptions, wilcoxon_sparse};

    for (continuity_correction, alternative, p) in [
        (false, Alternative::TwoSided, 0.5518446008772844),
        (false, Alternative::Greater, 0.7240776995613578),
        (false, Alternative::Less, 0.2759223004386422),
        (true, Alternative::TwoSided, 0.6100524768414184),
        (true, Alternative::Greater, 0.7517471579486987),
        (true, Alternative::Less, 0.3050262384207092),
    ] {
        let result = wilcoxon_sparse(
            &[-2.0, 3.0, 3.0],
            5,
            &[-1.0, 3.0, 4.0, 4.0],
            7,
            WilcoxonOptions {
                alternative,
                continuity_correction,
                tie_correction: true,
            },
        )
        .unwrap();
        assert_eq!(result.status, TestStatus::Ok);
        assert_eq!(result.u, Some(14.0));
        assert_eq!(result.auroc, Some(0.4));
        assert!((result.p_value.unwrap() - p).abs() < 1e-12);
    }
}

#[test]
fn wilcoxon_pairwise_reranks_and_one_vs_rest_reuses_the_full_population() {
    use kira_scg::de::WilcoxonOptions;

    let (dataset, groups) = fixture(ExpressionScale::RawRealCounts);
    let analysis = DifferentialExpression::new(&dataset, &groups).unwrap();
    let mut pair = analysis
        .wilcoxon(
            Contrasts::Pairwise {
                group: 2,
                reference: 1,
            },
            WilcoxonOptions::default(),
        )
        .unwrap();
    let pairwise = pair.gene(0).unwrap()[0];
    assert_eq!(pairwise.u, Some(2.0));
    assert_eq!(pairwise.auroc, Some(1.0));
    let mut rest = analysis
        .wilcoxon(Contrasts::AllVsRest, WilcoxonOptions::default())
        .unwrap();
    let rest = rest.gene(0).unwrap();
    assert_eq!(
        rest.iter()
            .map(|result| result.u.unwrap())
            .collect::<Vec<_>>(),
        [2.5, 1.5, 4.0]
    );
}

#[test]
fn wilcoxon_preserves_rank_for_u64_neighbors_and_handles_huge_zero_blocks() {
    use kira_scg::de::{TestStatus, WilcoxonOptions, wilcoxon_sparse};
    use kira_scg::types::CscInput;

    let (dataset, groups) = fixture(ExpressionScale::RawRealCounts);
    let exact = Dataset::new_integer(
        CscInput {
            n_cells: 6,
            n_genes: 2,
            col_ptr: vec![0, 1, 1, 2, 2, 2, 2],
            row_idx: vec![0, 0],
            values: vec![u64::MAX, u64::MAX - 1],
        },
        dataset.genes().to_vec(),
        dataset.cells().to_vec(),
    )
    .unwrap();
    let analysis = DifferentialExpression::new(&exact, &groups).unwrap();
    let mut pair = analysis
        .wilcoxon(
            Contrasts::Pairwise {
                group: 0,
                reference: 1,
            },
            WilcoxonOptions::default(),
        )
        .unwrap();
    assert_eq!(pair.gene(0).unwrap()[0].u, Some(2.5));

    let all_zero = wilcoxon_sparse(&[], 1, &[], 1_000_000, WilcoxonOptions::default()).unwrap();
    assert_eq!(all_zero.status, TestStatus::ZeroVariance);
    assert_eq!(all_zero.auroc, Some(0.5));
    assert_eq!(all_zero.p_value, None);
    let rare = wilcoxon_sparse(&[1.0], 1, &[], 1_000_000, WilcoxonOptions::default()).unwrap();
    assert_eq!(rare.status, TestStatus::Ok);
    assert_eq!(rare.auroc, Some(1.0));
    assert!((rare.z_score.unwrap() - 1_000f64).abs() < 1e-10);
}

#[test]
fn p_value_adjustment_uses_defined_tests_and_restores_gene_order() {
    use kira_scg::markers::{Adjustment, adjust_p_values};

    let p = [Some(0.04), None, Some(0.01), Some(0.04), Some(0.50)];
    let corrected = adjust_p_values(&p, Adjustment::Bh).unwrap();
    let expected = [
        Some(0.04 * 4.0 / 3.0),
        None,
        Some(0.04),
        Some(0.04 * 4.0 / 3.0),
        Some(0.50),
    ];
    assert_eq!(corrected, expected);
    assert_eq!(
        adjust_p_values(&p, Adjustment::Bonferroni).unwrap(),
        [Some(0.16), None, Some(0.04), Some(0.16), Some(1.0)]
    );
    assert_eq!(adjust_p_values(&p, Adjustment::None).unwrap(), p);
    assert!(adjust_p_values(&[Some(f64::NAN)], Adjustment::Bh).is_err());
}

#[test]
fn wilcoxon_auto_uses_exact_hypergeometric_tail_for_single_detection() {
    use kira_scg::de::{
        Alternative, PValueMethod, RankPValueOptions, WilcoxonOptions, wilcoxon_sparse,
        wilcoxon_sparse_with_p_value,
    };

    let test = WilcoxonOptions {
        alternative: Alternative::Greater,
        ..WilcoxonOptions::default()
    };
    let actual =
        wilcoxon_sparse_with_p_value(&[1.0], 10, &[], 990, test, RankPValueOptions::default())
            .unwrap();
    assert_eq!(actual.p_value_method, Some(PValueMethod::Exact));
    assert!((actual.p_value.unwrap() - 0.01).abs() < 1e-14);
    let asymptotic = wilcoxon_sparse(&[1.0], 10, &[], 990, test).unwrap();
    assert!(asymptotic.p_value.unwrap() < 2e-23);
    assert_eq!(actual.u, asymptotic.u);
    assert_eq!(actual.auroc, asymptotic.auroc);

    let reflected = wilcoxon_sparse_with_p_value(
        &[],
        990,
        &[1.0],
        10,
        WilcoxonOptions {
            alternative: Alternative::Less,
            ..test
        },
        RankPValueOptions::default(),
    )
    .unwrap();
    assert_eq!(reflected.p_value, actual.p_value);
}

#[test]
fn wilcoxon_permutation_methods_match_pooled_labels_with_signed_ties() {
    use kira_scg::de::{
        Alternative, PValueMethod, RankPValueOptions, WilcoxonOptions, wilcoxon_sparse_with_p_value,
    };

    let values = [-2.0, 4.0, 0.0, -2.0, 0.0];
    let pair_score = |left, right| match f64::total_cmp(&left, &right) {
        std::cmp::Ordering::Less => 0,
        std::cmp::Ordering::Equal => 1,
        std::cmp::Ordering::Greater => 2,
    };
    let score = |chosen: [usize; 2]| -> u32 {
        chosen
            .into_iter()
            .map(|i| {
                (0..values.len())
                    .filter(|j| !chosen.contains(j))
                    .map(|j| pair_score(values[i], values[j]))
                    .sum::<u32>()
            })
            .sum()
    };
    let observed = score([0, 1]);
    let scores: Vec<_> = (0..values.len())
        .flat_map(|i| (i + 1..values.len()).map(move |j| score([i, j])))
        .collect();
    let lower = scores.iter().filter(|&&sample| sample <= observed).count() as f64 / 10.0;
    let upper = scores.iter().filter(|&&sample| sample >= observed).count() as f64 / 10.0;
    for (alternative, expected) in [
        (Alternative::Less, lower),
        (Alternative::Greater, upper),
        (Alternative::TwoSided, (2.0 * lower.min(upper)).min(1.0)),
    ] {
        for (method, tolerance) in [
            (PValueMethod::Exact, 1e-14),
            (PValueMethod::Permutation, 0.02),
        ] {
            let test = || {
                wilcoxon_sparse_with_p_value(
                    &[-2.0, 4.0],
                    2,
                    &[-2.0],
                    3,
                    WilcoxonOptions {
                        alternative,
                        ..WilcoxonOptions::default()
                    },
                    RankPValueOptions {
                        method,
                        permutations: 10_000,
                        seed: 274,
                    },
                )
                .unwrap()
            };
            let actual = test();
            assert_eq!(actual.p_value_method, Some(method));
            assert_eq!(actual.u, Some(f64::from(observed) / 2.0));
            assert!((actual.p_value.unwrap() - expected).abs() < tolerance);
            assert_eq!(actual.p_value, test().p_value);
        }
    }
}
