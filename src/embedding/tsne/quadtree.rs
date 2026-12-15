use crate::Result;

use super::super::product;

const LEAF_SIZE: usize = 8;
const MAX_DEPTH: usize = 40;

struct Node {
    low: usize,
    high: usize,
    center: [f64; 2],
    width: f64,
    children: [Option<usize>; 4],
}

pub(super) fn workspace_bytes(n: usize) -> Result<usize> {
    // Non-leaves partition their points into at least two nonempty children.
    product(n, 2 * size_of::<Node>() + 3 * size_of::<usize>())
}

struct Tree<'a> {
    coords: &'a [f64],
    nodes: Vec<Node>,
    indices: Vec<usize>,
    ranks: Vec<usize>,
}

impl<'a> Tree<'a> {
    fn new(coords: &'a [f64]) -> Self {
        let n = coords.len() / 2;
        let mut tree = Self {
            coords,
            nodes: Vec::with_capacity(2 * n),
            indices: (0..n).collect(),
            ranks: vec![0; n],
        };
        tree.build(0, n, 0);
        for (rank, &index) in tree.indices.iter().enumerate() {
            tree.ranks[index] = rank;
        }
        tree
    }

    fn build(&mut self, low: usize, high: usize, depth: usize) -> usize {
        let mut minimum = [f64::INFINITY; 2];
        let mut maximum = [f64::NEG_INFINITY; 2];
        let mut center = [0.0; 2];
        for &index in &self.indices[low..high] {
            for axis in 0..2 {
                let value = self.coords[index * 2 + axis];
                minimum[axis] = minimum[axis].min(value);
                maximum[axis] = maximum[axis].max(value);
                center[axis] += value;
            }
        }
        let midpoint = [
            minimum[0] + (maximum[0] - minimum[0]) * 0.5,
            minimum[1] + (maximum[1] - minimum[1]) * 0.5,
        ];
        let width = (maximum[0] - minimum[0]).max(maximum[1] - minimum[1]);
        let mass = (high - low) as f64;
        let index = self.nodes.len();
        self.nodes.push(Node {
            low,
            high,
            width,
            center: if width == 0.0 {
                minimum
            } else {
                [center[0] / mass, center[1] / mass]
            },
            children: [None; 4],
        });
        if width == 0.0 || high - low <= LEAF_SIZE || depth >= MAX_DEPTH {
            return index;
        }
        let split_x = self.partition(low, high, 0, midpoint[0]);
        let split_l = self.partition(low, split_x, 1, midpoint[1]);
        let split_r = self.partition(split_x, high, 1, midpoint[1]);
        let edges = [low, split_l, split_x, split_r, high];
        if edges.windows(2).any(|edge| edge[1] - edge[0] == high - low) {
            // Finite precision can round the midpoint to an endpoint.
            return index;
        }
        for (quadrant, pair) in edges.windows(2).enumerate() {
            if pair[0] < pair[1] {
                self.nodes[index].children[quadrant] =
                    Some(self.build(pair[0], pair[1], depth + 1));
            }
        }
        index
    }

    fn partition(&mut self, low: usize, high: usize, axis: usize, midpoint: f64) -> usize {
        let mut left = low;
        for index in low..high {
            if self.coords[self.indices[index] * 2 + axis] < midpoint {
                self.indices.swap(index, left);
                left += 1;
            }
        }
        left
    }

    fn accumulate(&self, node: usize, point: usize, theta_squared: f64, force: &mut [f64]) -> f64 {
        let node = &self.nodes[node];
        let x = self.coords[point * 2];
        let y = self.coords[point * 2 + 1];
        let dx = x - node.center[0];
        let dy = y - node.center[1];
        let distance = dx * dx + dy * dy;
        let contains = (node.low..node.high).contains(&self.ranks[point]);
        if node.width == 0.0 || (!contains && node.width.powi(2) < theta_squared * distance) {
            let mass = (node.high - node.low - usize::from(contains)) as f64;
            let q = 1.0 / (1.0 + distance);
            force[0] += mass * q * q * dx;
            force[1] += mass * q * q * dy;
            return mass * q;
        }
        if node.children.iter().all(Option::is_none) {
            let mut sum = 0.0;
            for &other in &self.indices[node.low..node.high] {
                if other == point {
                    continue;
                }
                let dx = x - self.coords[2 * other];
                let dy = y - self.coords[2 * other + 1];
                let q = 1.0 / (1.0 + dx * dx + dy * dy);
                force[0] += q * q * dx;
                force[1] += q * q * dy;
                sum += q;
            }
            sum
        } else {
            node.children
                .iter()
                .flatten()
                .map(|&child| self.accumulate(child, point, theta_squared, force))
                .sum()
        }
    }
}

pub(super) fn repulsion(positions: &[f64], theta: f64, forces: &mut [f64]) -> f64 {
    let tree = Tree::new(positions);
    let calculate = |(block, values): (usize, &mut [f64])| {
        values
            .as_chunks_mut::<2>()
            .0
            .iter_mut()
            .enumerate()
            .map(|(row, force)| tree.accumulate(0, block * 512 + row, theta * theta, force))
            .sum::<f64>()
    };
    #[cfg(feature = "threads")]
    {
        use rayon::prelude::*;
        // Fixed blocks keep the normalization reduction independent of thread count.
        let mut sums = Vec::new();
        forces
            .par_chunks_mut(1024)
            .enumerate()
            .map(calculate)
            .collect_into_vec(&mut sums);
        sums.into_iter().sum()
    }
    #[cfg(not(feature = "threads"))]
    forces.chunks_mut(1024).enumerate().map(calculate).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_angle_matches_direct_forces_even_with_duplicates() {
        let positions: Vec<_> = (0..100)
            .flat_map(|i| [(i % 7) as f64, (i % 5) as f64])
            .collect();
        let mut forces = vec![0.0; positions.len()];
        let z = repulsion(&positions, 0.0, &mut forces);
        let mut expect_z = 0.0;
        for a in 0..100 {
            let mut expect = [0.0; 2];
            for b in 0..100 {
                if a == b {
                    continue;
                }
                let dx = positions[2 * a] - positions[2 * b];
                let dy = positions[2 * a + 1] - positions[2 * b + 1];
                let q = 1.0 / (1.0 + dx * dx + dy * dy);
                expect_z += q;
                expect[0] += q * q * dx;
                expect[1] += q * q * dy;
            }
            for axis in 0..2 {
                assert!((forces[2 * a + axis] - expect[axis]).abs() < 1e-12);
            }
        }
        assert!((z - expect_z).abs() < 1e-9);
    }
}
