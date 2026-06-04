mod common;

use kira_scio::SoaCscMatrix;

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
    log_normalize_csc(&mut m, 10000.0, false).unwrap();

    let expected = [
        2500.0_f32.ln_1p(),
        7500.0_f32.ln_1p(),
        5000.0_f32.ln_1p(),
        5000.0_f32.ln_1p(),
        10000.0_f32.ln_1p(),
    ];
    for (i, e) in expected.iter().enumerate() {
        assert!(
            (m.values[i] - e).abs() < 1e-3,
            "i={i}: got {} expected {}",
            m.values[i],
            e
        );
    }
}

#[test]
fn rejects_invalid_scale_factor() {
    let mut m = SoaCscMatrix {
        n_cells: 1,
        n_genes: 1,
        col_ptr: vec![0usize, 1usize],
        row_idx: vec![0usize],
        values: vec![1.0],
    };
    assert!(log_normalize_csc(&mut m, 0.0, false).is_err());
    assert!(log_normalize_csc(&mut m, -1.0, false).is_err());
    assert!(log_normalize_csc(&mut m, f32::NAN, false).is_err());
    assert!(log_normalize_csc(&mut m, f32::INFINITY, false).is_err());
}
