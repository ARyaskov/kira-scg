use crate::error::{Error, Result};
use crate::sparse::SparseCSC;

pub fn gene_mean_variance(matrix: &SparseCSC) -> Result<(Vec<f32>, Vec<f32>)> {
    let n_genes = matrix.n_rows;
    let n_cells = matrix.n_cols as f32;
    if n_cells == 0.0 {
        return Err(Error::invalid("n_cells is zero"));
    }

    let nnz = matrix.values.len();
    let mut rows = Vec::with_capacity(nnz);
    let mut vals = Vec::with_capacity(nnz);

    for c in 0..matrix.n_cols {
        let start = matrix.col_ptr[c] as usize;
        let end = matrix.col_ptr[c + 1] as usize;
        for i in start..end {
            rows.push(matrix.row_idx[i]);
            vals.push(matrix.values[i]);
        }
    }

    radix_sort_rows(&mut rows, &mut vals);

    let mut means = vec![0f32; n_genes];
    let mut vars = vec![0f32; n_genes];

    let mut idx = 0usize;
    for g in 0..n_genes {
        let mut count = 0u32;
        let mut mean = 0f32;
        let mut m2 = 0f32;
        while idx < rows.len() && rows[idx] as usize == g {
            let x = vals[idx];
            count += 1;
            let delta = x - mean;
            mean += delta / count as f32;
            let delta2 = x - mean;
            m2 += delta * delta2;
            idx += 1;
        }

        let zeros = (matrix.n_cols as u32).saturating_sub(count);
        if zeros > 0 {
            let n = count as f32;
            let k = zeros as f32;
            let total = n + k;
            if total > 0.0 {
                let delta = mean;
                let m2_total = m2 + delta * delta * (n * k / total);
                mean = (mean * n) / total;
                m2 = m2_total;
            }
        }

        let total = matrix.n_cols as f32;
        means[g] = mean;
        vars[g] = if total > 0.0 { m2 / total } else { 0.0 };
    }

    Ok((means, vars))
}

fn radix_sort_rows(rows: &mut [u32], vals: &mut [f32]) {
    if rows.len() <= 1 {
        return;
    }
    let n = rows.len();
    let mut tmp_rows = vec![0u32; n];
    let mut tmp_vals = vec![0f32; n];

    radix_pass(rows, vals, &mut tmp_rows, &mut tmp_vals, 0);
    radix_pass(&tmp_rows, &tmp_vals, rows, vals, 16);
}

fn radix_pass(
    in_rows: &[u32],
    in_vals: &[f32],
    out_rows: &mut [u32],
    out_vals: &mut [f32],
    shift: u32,
) {
    const RADIX: usize = 1 << 16;
    let mut counts = vec![0u32; RADIX];

    for &r in in_rows {
        let key = ((r >> shift) & 0xffff) as usize;
        counts[key] += 1;
    }

    let mut sum = 0u32;
    for c in counts.iter_mut() {
        let tmp = *c;
        *c = sum;
        sum += tmp;
    }

    for i in 0..in_rows.len() {
        let r = in_rows[i];
        let key = ((r >> shift) & 0xffff) as usize;
        let pos = counts[key] as usize;
        out_rows[pos] = r;
        out_vals[pos] = in_vals[i];
        counts[key] += 1;
    }
}
