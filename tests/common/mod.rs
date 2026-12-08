use kira_scio::SoaCscMatrix;

/// Build a CSC from a list of `(cell, gene, value)` triples.
/// Shared by the `hvg_stats` and `normalize` integration tests.
pub fn build_csc(n_cells: usize, n_genes: usize, triples: &[(u32, u32, f32)]) -> SoaCscMatrix {
    SoaCscMatrix::try_from_triplets(n_cells, n_genes, triples.to_vec())
        .unwrap()
        .0
}
