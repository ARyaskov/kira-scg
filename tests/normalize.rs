mod common;

use kira_scg::normalize::log_normalize_csc;

#[test]
fn fused_pass_matches_two_pass_reference() {
    let triples: [(u32, u32, f32); 5] = [
        (0, 0, 1.0),
        (0, 1, 3.0),
        (1, 0, 2.0),
        (1, 1, 2.0),
        (2, 1, 5.0),
    ];
    let mut m = common::build_csc(3, 2, &triples);
    let structure = (m.row_idx().as_ptr(), m.col_ptr().as_ptr());
    log_normalize_csc(&mut m, 10000.0, false).unwrap();
    assert_eq!(structure, (m.row_idx().as_ptr(), m.col_ptr().as_ptr()));

    let expected = [
        2500.0_f32.ln_1p(),
        7500.0_f32.ln_1p(),
        5000.0_f32.ln_1p(),
        5000.0_f32.ln_1p(),
        10000.0_f32.ln_1p(),
    ];
    for (i, e) in expected.iter().enumerate() {
        assert!(
            (m.values()[i] - e).abs() < 1e-3,
            "i={i}: got {} expected {}",
            m.values()[i],
            e
        );
    }
}

#[test]
fn rejects_invalid_scale_factor() {
    let mut m = common::build_csc(1, 1, &[(0, 0, 1.0)]);
    assert!(log_normalize_csc(&mut m, 0.0, false).is_err());
    assert!(log_normalize_csc(&mut m, -1.0, false).is_err());
    assert!(log_normalize_csc(&mut m, f32::NAN, false).is_err());
    assert!(log_normalize_csc(&mut m, f32::INFINITY, false).is_err());
}

#[test]
fn normalizes_small_counts_and_large_column_sums_without_overflow() {
    let mut data = common::build_csc(
        2,
        2,
        &[
            (0, 0, f32::MIN_POSITIVE),
            (1, 0, f32::MAX),
            (1, 1, f32::MAX),
        ],
    );
    log_normalize_csc(&mut data, 10000.0, false).unwrap();
    let expected = [10000.0_f32.ln_1p(), 5000.0_f32.ln_1p(), 5000.0_f32.ln_1p()];
    for (&got, want) in data.values().iter().zip(expected) {
        assert!((got - want).abs() <= 1e-6, "{got} != {want}");
    }
}

#[test]
fn underflow_leaves_the_validated_input_unchanged() {
    let mut matrix = common::build_csc(1, 2, &[(0, 0, 1.0), (0, 1, f32::MAX)]);
    let error = log_normalize_csc(&mut matrix, f32::MIN_POSITIVE, true).unwrap_err();
    assert!(error.to_string().contains("invalid normalized CSC"));
    assert_eq!(matrix.values(), &[1.0, f32::MAX]);
    matrix.validate().unwrap();
}
