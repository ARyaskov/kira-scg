use cblas::{Layout, Transpose};

pub fn set_blas_threads_to_one() {
    #[cfg(target_os = "linux")]
    unsafe {
        openblas_set_num_threads(1);
    }
}

#[cfg(target_os = "linux")]
extern "C" {
    fn openblas_set_num_threads(threads: i32);
}

pub fn sgemm(
    layout: Layout,
    trans_a: Transpose,
    trans_b: Transpose,
    m: i32,
    n: i32,
    k: i32,
    alpha: f32,
    a: &[f32],
    lda: i32,
    b: &[f32],
    ldb: i32,
    beta: f32,
    c: &mut [f32],
    ldc: i32,
) {
    unsafe {
        cblas::sgemm(
            layout, trans_a, trans_b, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc,
        );
    }
}

pub fn geqrf(m: i32, n: i32, a: &mut [f32], lda: i32) -> Vec<f32> {
    let k = m.min(n) as usize;
    let mut tau = vec![0f32; k];
    let mut work = vec![0f32; 1];
    let _info = unsafe { lapack::sgeqrf(m, n, a, lda, &mut tau, &mut work, -1) };
    let lwork = work[0].max(1.0) as i32;
    let mut work = vec![0f32; lwork as usize];
    let _info = unsafe { lapack::sgeqrf(m, n, a, lda, &mut tau, &mut work, lwork) };
    tau
}

pub fn orgqr(m: i32, n: i32, k: i32, a: &mut [f32], lda: i32, tau: &mut [f32]) {
    let mut work = vec![0f32; 1];
    let _info = unsafe { lapack::sorgqr(m, n, k, a, lda, tau, &mut work, -1) };
    let lwork = work[0].max(1.0) as i32;
    let mut work = vec![0f32; lwork as usize];
    let _info = unsafe { lapack::sorgqr(m, n, k, a, lda, tau, &mut work, lwork) };
}

pub fn gesdd(
    jobz: u8,
    m: i32,
    n: i32,
    a: &mut [f32],
    lda: i32,
    s: &mut [f32],
    u: &mut [f32],
    ldu: i32,
    vt: &mut [f32],
    ldvt: i32,
) {
    let mn = m.min(n) as usize;
    let mut iwork = vec![0i32; (8 * mn) as usize];
    let mut work = vec![0f32; 1];
    let _info = unsafe {
        lapack::sgesdd(
            jobz, m, n, a, lda, s, u, ldu, vt, ldvt, &mut work, -1, &mut iwork,
        )
    };
    let lwork = work[0].max(1.0) as i32;
    let mut work = vec![0f32; lwork as usize];
    let _info = unsafe {
        lapack::sgesdd(
            jobz, m, n, a, lda, s, u, ldu, vt, ldvt, &mut work, lwork, &mut iwork,
        )
    };
}
