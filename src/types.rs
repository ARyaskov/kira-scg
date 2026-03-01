use crate::sparse::SparseCSC;

#[derive(Debug, Clone)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub kind: Option<String>,
    pub is_mito: bool,
}

#[derive(Debug, Clone)]
pub struct Cell {
    pub id: String,
}

#[derive(Debug)]
pub struct Dataset {
    pub matrix: SparseCSC,
    pub genes: Vec<Gene>,
    pub cells: Vec<Cell>,
}
