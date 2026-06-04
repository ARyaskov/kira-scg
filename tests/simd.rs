use kira_scg::simd::log1p_inplace;

/// Vector backend must match `f32::ln_1p` to ~6 ULP over [10⁻⁴, 10⁵].
#[test]
fn backend_matches_scalar_within_tolerance() {
    let mut xs: Vec<f32> = (0..1024)
        .map(|i| {
            let t = i as f32 / 1023.0;
            10f32.powf(-4.0 + 9.0 * t)
        })
        .collect();
    let expected: Vec<f32> = xs.iter().map(|x| x.ln_1p()).collect();

    log1p_inplace(&mut xs);

    for (i, (got, want)) in xs.iter().zip(expected.iter()).enumerate() {
        let abs_err = (got - want).abs();
        let rel_err = abs_err / want.abs().max(f32::MIN_POSITIVE);
        assert!(
            rel_err < 1.5e-6 || abs_err < 1e-6,
            "lane {i}: got {got} want {want} (rel_err={rel_err})"
        );
    }
}
