use crate::error::{Error, Result};
use crate::sparse::SparseCSC;

pub fn build_csc_from_coo(
    n_rows: usize,
    n_cols: usize,
    rows: &[u32],
    cols: &[u32],
    vals: &[f32],
) -> Result<SparseCSC> {
    if rows.len() != cols.len() || rows.len() != vals.len() {
        return Err(Error::invalid("COO arrays length mismatch"));
    }
    if n_cols > u32::MAX as usize {
        return Err(Error::invalid("n_cols exceeds u32::MAX"));
    }
    let nnz = rows.len();
    if nnz > u32::MAX as usize {
        return Err(Error::invalid("nnz exceeds u32::MAX"));
    }

    let mut col_counts = vec![0u32; n_cols];
    for &c in cols {
        let c_usize = c as usize;
        if c_usize >= n_cols {
            return Err(Error::invalid("column index out of bounds"));
        }
        let next = col_counts[c_usize]
            .checked_add(1)
            .ok_or_else(|| Error::invalid("column count overflow while building CSC"))?;
        col_counts[c_usize] = next;
    }

    let mut col_ptr = vec![0u32; n_cols + 1];
    let mut sum: u64 = 0;
    for (i, &count) in col_counts.iter().enumerate() {
        sum += count as u64;
        if sum > u32::MAX as u64 {
            return Err(Error::invalid("col_ptr overflow while building CSC"));
        }
        col_ptr[i + 1] = sum as u32;
    }

    let mut write_cursor = col_ptr[..n_cols].to_vec();
    let mut row_idx = vec![0u32; nnz];
    let mut values = vec![0f32; nnz];

    let n_rows_u32 = n_rows as u32;
    for i in 0..nnz {
        let r = rows[i];
        let c = cols[i];
        if r >= n_rows_u32 {
            return Err(Error::invalid("row index out of bounds"));
        }
        let c_usize = c as usize;
        let pos = write_cursor[c_usize] as usize;
        write_cursor[c_usize] += 1;
        row_idx[pos] = r;
        values[pos] = vals[i];
    }

    Ok(SparseCSC {
        n_rows,
        n_cols,
        col_ptr,
        row_idx,
        values,
    })
}
