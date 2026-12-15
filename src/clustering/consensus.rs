//! Compare partitions on common cells without a dense cell-pair matrix.
#[derive(Default)]
pub(crate) struct Stability {
    probes: Vec<(Vec<usize>, Vec<u32>)>,
    scratch: Vec<u64>,
}

impl Stability {
    pub(crate) fn contains(&self, rows: &[usize]) -> bool {
        self.probes.iter().any(|(other, _)| other == rows)
    }

    pub(crate) fn push(&mut self, rows: Vec<usize>, labels: Vec<u32>) {
        debug_assert_eq!(rows.len(), labels.len());
        self.probes.push((rows, labels));
    }

    pub(crate) fn count(&self) -> usize {
        self.probes.len()
    }

    pub(super) fn agreement(&mut self, labels: &[usize]) -> f64 {
        let mut sum = 0.;
        for (rows, other) in &self.probes {
            let n = rows.len() as u64;
            self.scratch.clear();
            self.scratch
                .extend(rows.iter().map(|&row| labels[row] as u64));
            let left = pairs(&mut self.scratch);
            self.scratch.clear();
            self.scratch.extend(other.iter().copied().map(u64::from));
            let right = pairs(&mut self.scratch);
            self.scratch.clear();
            self.scratch.extend(
                rows.iter()
                    .zip(other)
                    .map(|(&row, &y)| ((labels[row] as u64) << 32) | u64::from(y)),
            );
            let common = pairs(&mut self.scratch);
            sum += adjusted_rand(n * (n - 1) / 2, left, right, common);
        }
        sum / self.count() as f64
    }
}

fn pairs(keys: &mut [u64]) -> u64 {
    keys.sort_unstable();
    keys.chunk_by(|a, b| a == b)
        .map(|group| {
            let count = group.len() as u64;
            count * (count - 1) / 2
        })
        .sum()
}

fn adjusted_rand(total: u64, left: u64, right: u64, shared: u64) -> f64 {
    // Use integer products before converting the signed numerator to f64.
    let total = i128::from(total);
    let left = i128::from(left);
    let right = i128::from(right);
    let chance = 2 * left * right;
    let denom = (left + right) * total - chance;
    if denom == 0 {
        return 1.0;
    }
    (2 * i128::from(shared) * total - chance) as f64 / denom as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compare_on_retained_rows_only_and_ignore_label_names() {
        let mut pool = Stability::default();
        pool.push(vec![0, 2, 3, 5], vec![0, 0, 1, 1]);
        assert_eq!(pool.agreement(&[1, 8, 1, 0, 7, 0]), 1.0);
        assert_eq!(pool.agreement(&[1, 8, 0, 1, 7, 0]), -0.5);
        assert_eq!(adjusted_rand(6, 6, 6, 6), 1.0);
        assert_eq!(adjusted_rand(6, 0, 0, 0), 1.0);
        assert_eq!(adjusted_rand(6, 6, 0, 0), 0.0);
    }
}
