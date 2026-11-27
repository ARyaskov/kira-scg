use kira_scg::types::is_mitochondrial;

#[test]
fn matches_human_mito_uppercase() {
    assert!(is_mitochondrial("MT-CO1", ""));
    assert!(is_mitochondrial("", "MT-ND1"));
}

#[test]
fn matches_mouse_mito_mixed_case() {
    assert!(is_mitochondrial("mt-Co1", ""));
    assert!(is_mitochondrial("", "Mt-Nd1"));
}

#[test]
fn matches_flybase_colon() {
    assert!(is_mitochondrial("mt:CoI", ""));
}

#[test]
fn rejects_non_mito() {
    assert!(!is_mitochondrial("MTR", "MTRNR1"));
    assert!(!is_mitochondrial("ACTB", "Actb"));
}

#[test]
fn canonical_counts_and_filtered_metadata_remain_aligned() {
    use kira_scg::Matrix;
    use kira_scg::filter::filter_dataset;
    use kira_scg::types::{Cell, Dataset, Gene};

    let matrix = Matrix {
        n_cells: 3,
        n_genes: 3,
        col_ptr: vec![0, 4, 5, 7],
        row_idx: vec![2, 0, 2, 1, 1, 2, 0],
        values: vec![1.0, 4.0, 2.0, 0.0, 9.0, 5.0, 2.0],
    };
    let genes: Vec<_> = ["a", "b", "c"]
        .into_iter()
        .map(|id| Gene {
            id: id.into(),
            name: id.into(),
            kind: None,
            is_mito: false,
        })
        .collect();
    let cells: Vec<_> = ["x", "y", "z"]
        .into_iter()
        .map(|id| Cell { id: id.into() })
        .collect();

    let mut malformed = matrix.clone();
    malformed.col_ptr[2] = 9;
    assert!(Dataset::new(malformed, genes.clone(), cells.clone()).is_err());
    let mut malformed = matrix.clone();
    malformed.values[0] = f32::NAN;
    assert!(Dataset::new(malformed, genes.clone(), cells.clone()).is_err());
    let all = Dataset::new(matrix, genes, cells).unwrap();
    assert_eq!(all.matrix().values, [4.0, 3.0, 9.0, 2.0, 5.0]);

    let subset = filter_dataset(all, &[false, true, true], &[true, false, true]).unwrap();
    assert_eq!(subset.matrix().col_ptr, [0, 1, 2]);
    assert_eq!(subset.matrix().row_idx, [1, 1]);
    assert_eq!(subset.matrix().values, [3.0, 5.0]);
    assert_eq!(&*subset.genes()[1].id, "c");
    assert_eq!(&*subset.cells()[1].id, "z");
    assert!(filter_dataset(subset, &[true], &[true, true]).is_err());
}
