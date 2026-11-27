use kira_scg::simd::log1p_inplace;

/// Check rounding-sensitive inputs, ordinary counts, and the scalar tail.
#[test]
fn backend_matches_scalar_within_tolerance() {
    let mut xs: Vec<f32> = (0..1024)
        .map(|i| {
            let t = i as f32 / 1023.0;
            10f32.powf(-37.0 + 75.0 * t)
        })
        .collect();
    xs.extend([
        f32::from_bits(1),
        f32::MAX,
        0.0,
        5e-9,
        0.5,
        2.0,
        10.0,
        1e-18,
        12.0,
    ]);
    let expected: Vec<f32> = xs.iter().map(|x| x.ln_1p()).collect();

    log1p_inplace(&mut xs);

    for (i, (got, want)) in xs.iter().zip(expected.iter()).enumerate() {
        let abs_err = (got - want).abs();
        let rel_err = abs_err / want.abs().max(f32::MIN_POSITIVE);
        assert!(
            rel_err < 1.5e-6 || abs_err <= f32::from_bits(4),
            "lane {i}: got {got} want {want} (rel_err={rel_err})"
        );
    }
}
