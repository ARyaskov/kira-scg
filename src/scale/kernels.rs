use faer::{Mat, Par};

pub(super) const SKETCH_BLOCK: usize = 4;

pub(super) fn block_columns(rhs: &Mat<f64>, start: usize, width: usize) -> [&[f64]; SKETCH_BLOCK] {
    // The last block may be short. Extra lanes borrow its last column and their
    // results are discarded, preserving the fixed-size arithmetic in the hot loop.
    std::array::from_fn(|lane| rhs.col_as_slice(start + lane.min(width - 1)))
}

pub(super) fn project_blocks(
    rows: usize,
    columns: usize,
    par: Par,
    fill: impl Fn(usize, &mut [&mut [f64]]) + Sync,
) -> Mat<f64> {
    let mut output = Mat::<f64>::zeros(rows, columns);
    let mut views: Vec<_> = output
        .col_iter_mut()
        .map(|out| {
            out.try_as_col_major_mut()
                .expect("owned matrix columns are contiguous")
                .as_slice_mut()
        })
        .collect();
    #[cfg(feature = "threads")]
    if matches!(par, Par::Rayon(_)) {
        use rayon::prelude::*;
        views
            .par_chunks_mut(SKETCH_BLOCK)
            .enumerate()
            .for_each(|(block, columns)| fill(block * SKETCH_BLOCK, columns));
        return output;
    }
    #[cfg(not(feature = "threads"))]
    let _ = par;
    for (block, columns) in views.chunks_mut(SKETCH_BLOCK).enumerate() {
        fill(block * SKETCH_BLOCK, columns);
    }
    output
}

pub(super) fn project_columns(
    n_rows: usize,
    rhs: &Mat<f64>,
    par: Par,
    fill: impl Fn(&[f64], &mut [f64]) + Sync,
) -> Mat<f64> {
    let mut output = Mat::<f64>::zeros(n_rows, rhs.ncols());
    #[cfg(feature = "threads")]
    if matches!(par, Par::Rayon(_)) {
        use rayon::prelude::*;
        output
            .par_col_iter_mut()
            .enumerate()
            .for_each(|(column, out)| {
                fill(
                    rhs.col_as_slice(column),
                    out.try_as_col_major_mut()
                        .expect("owned matrix columns are contiguous")
                        .as_slice_mut(),
                )
            });
        return output;
    }
    #[cfg(not(feature = "threads"))]
    let _ = par;
    for (column, out) in output.col_iter_mut().enumerate() {
        fill(
            rhs.col_as_slice(column),
            out.try_as_col_major_mut()
                .expect("owned matrix columns are contiguous")
                .as_slice_mut(),
        );
    }
    output
}
