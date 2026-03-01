use crate::error::{Error, Result};

#[derive(Debug)]
pub struct SparseCSC {
    pub n_rows: usize,
    pub n_cols: usize,
    pub col_ptr: Vec<u32>,
    pub row_idx: Vec<u32>,
    pub values: Vec<f32>,
}

impl SparseCSC {
    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    pub fn validate(&self) -> Result<()> {
        if self.col_ptr.len() != self.n_cols + 1 {
            return Err(Error::invalid("col_ptr length does not match n_cols + 1"));
        }
        if self.row_idx.len() != self.values.len() {
            return Err(Error::invalid("row_idx and values length mismatch"));
        }
        let nnz = self.values.len();
        if self.col_ptr[self.n_cols] as usize != nnz {
            return Err(Error::invalid("col_ptr last entry does not equal nnz"));
        }
        let mut prev = 0u32;
        for &v in &self.col_ptr {
            if v < prev {
                return Err(Error::invalid("col_ptr is not monotonic"));
            }
            prev = v;
        }
        let n_rows = self.n_rows as u32;
        for &r in &self.row_idx {
            if r >= n_rows {
                return Err(Error::invalid("row index out of bounds"));
            }
        }
        Ok(())
    }
}
