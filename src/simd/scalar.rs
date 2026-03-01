pub fn log1p_inplace(xs: &mut [f32]) {
    for x in xs {
        *x = x.ln_1p();
    }
}
