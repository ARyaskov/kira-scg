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
