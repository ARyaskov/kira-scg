use kira_scio::SoaCscMatrix;

/// Build a CSC from a list of `(cell, gene, value)` triples.
/// Shared by the `hvg_stats` and `normalize` integration tests.
pub fn build_csc(n_cells: usize, n_genes: usize, triples: &[(u32, u32, f32)]) -> SoaCscMatrix {
    let mut col_ptr = vec![0usize; n_cells + 1];
    for &(c, _, _) in triples {
        col_ptr[c as usize + 1] += 1;
    }
    for i in 1..col_ptr.len() {
        col_ptr[i] += col_ptr[i - 1];
    }
    let nnz = triples.len();
    let mut row_idx = vec![0usize; nnz];
    let mut values = vec![0f32; nnz];
    let mut cursor = col_ptr.clone();
    for &(c, g, v) in triples {
        let pos = cursor[c as usize];
        row_idx[pos] = g as usize;
        values[pos] = v;
        cursor[c as usize] += 1;
    }
    SoaCscMatrix {
        n_cells,
        n_genes,
        col_ptr,
        row_idx,
        values,
    }
}
