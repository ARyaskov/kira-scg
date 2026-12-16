use std::{cmp::Ordering, collections::BinaryHeap};

use faer::{
    Accum, Mat, MatRef,
    linalg::{matmul::matmul, solvers::Svd},
};

use crate::{Error, Result};

use super::{Args, Method};

pub(super) struct Anchor {
    pub reference: usize,
    pub query: usize,
    pub distance: f64,
}

pub(super) struct Mapped {
    pub reference: Vec<Vec<f64>>,
    pub query: Vec<Vec<f64>>,
    pub anchors: Vec<Anchor>,
    /// Normalized weights on reference cells for each query cell.
    pub weights: Vec<Vec<(usize, f64)>>,
}

#[derive(Debug, Copy, Clone)]
pub(super) struct Neighbor {
    pub index: usize,
    pub distance: f64,
    rank: usize,
}

impl PartialEq for Neighbor {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Neighbor {}
impl PartialOrd for Neighbor {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Neighbor {
    fn cmp(&self, other: &Self) -> Ordering {
        self.distance
            .total_cmp(&other.distance)
            .then(self.rank.cmp(&other.rank))
    }
}

pub(super) fn ranks(ids: &[String]) -> Vec<usize> {
    let mut sorted: Vec<_> = (0..ids.len()).collect();
    sorted.sort_unstable_by_key(|&i| &ids[i]);
    let mut ranks = vec![0; sorted.len()];
    for (rank, index) in sorted.into_iter().enumerate() {
        ranks[index] = rank;
    }
    ranks
}

fn distance(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}

pub(super) fn nearest(
    point: &[f64],
    candidates: &[Vec<f64>],
    ranks: &[usize],
    k: usize,
) -> Vec<Neighbor> {
    let k = k.min(candidates.len());
    let mut nearest = BinaryHeap::with_capacity(k);
    for (index, candidate) in candidates.iter().enumerate() {
        let neighbor = Neighbor {
            index,
            distance: distance(point, candidate),
            rank: ranks[index],
        };
        if nearest.len() < k {
            nearest.push(neighbor);
        } else if let Some(mut worst) = nearest.peek_mut()
            && neighbor < *worst
        {
            *worst = neighbor;
        }
    }
    nearest.into_sorted_vec()
}

fn decomposition(x: MatRef<'_, f64>) -> Result<Svd<f64>> {
    Svd::new_thin(x).map_err(|e| Error::linalg("mapping svd", format!("{e:?}")))
}

fn multiply(x: MatRef<'_, f64>, y: MatRef<'_, f64>) -> Mat<f64> {
    let mut result = Mat::zeros(x.nrows(), y.ncols());
    matmul(
        result.as_mut(),
        Accum::Replace,
        x,
        y,
        1.0,
        crate::pca::operator::parallelism(),
    );
    result
}

fn rows(matrix: MatRef<'_, f64>) -> Vec<Vec<f64>> {
    (0..matrix.nrows())
        .map(|r| (0..matrix.ncols()).map(|c| matrix[(r, c)]).collect())
        .collect()
}

fn unit_rows(matrix: MatRef<'_, f64>) -> Vec<Vec<f64>> {
    let mut rows = rows(matrix);
    for row in &mut rows {
        let norm = row.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm > 0.0 {
            row.iter_mut().for_each(|value| *value /= norm);
        }
    }
    rows
}

fn cell_standardized(x: &Mat<f64>) -> Mat<f64> {
    let n = x.ncols() as f64;
    let means: Vec<_> = (0..x.nrows())
        .map(|row| (0..x.ncols()).map(|col| x[(row, col)]).sum::<f64>() / n)
        .collect();
    let sd: Vec<_> = (0..x.nrows())
        .map(|row| {
            ((0..x.ncols())
                .map(|col| (x[(row, col)] - means[row]).powi(2))
                .sum::<f64>()
                / (n - 1.0))
                .sqrt()
        })
        .collect();
    Mat::from_fn(x.nrows(), x.ncols(), |row, col| {
        if sd[row] == 0.0 {
            0.0
        } else {
            (x[(row, col)] - means[row]) / sd[row]
        }
    })
}

fn rank(svd: &Svd<f64>, rows: usize, cols: usize) -> usize {
    let tol = (rows.max(cols) as f64) * f64::EPSILON * svd.S()[0];
    (0..rows.min(cols))
        .take_while(|&i| svd.S()[i] > tol)
        .count()
}

fn mutual(
    ref_space: (&[Vec<f64>], &[Vec<f64>]),
    query_space: (&[Vec<f64>], &[Vec<f64>]),
    ref_ranks: &[usize],
    query_ranks: &[usize],
    k: usize,
) -> Vec<Anchor> {
    let (references, queries_in_ref) = ref_space;
    let (refs_in_query, queries) = query_space;
    let reverse: Vec<_> = refs_in_query
        .iter()
        .map(|r| nearest(r, queries, query_ranks, k))
        .collect();
    queries_in_ref
        .iter()
        .enumerate()
        .flat_map(|(query, q)| {
            let reverse = &reverse;
            nearest(q, references, ref_ranks, k)
                .into_iter()
                .filter_map(move |hit| {
                    let partner = reverse[hit.index].iter().find(|r| r.index == query)?;
                    Some(Anchor {
                        query,
                        reference: hit.index,
                        distance: (hit.distance + partner.distance) * 0.5,
                    })
                })
        })
        .collect()
}

pub(super) fn align(
    x: &Mat<f64>,
    y: &Mat<f64>,
    ref_ids: &[String],
    query_ids: &[String],
    args: &Args,
) -> Result<Mapped> {
    let rx = decomposition(x.as_ref())?;
    let ref_dims = args.dimensions.min(rank(&rx, x.nrows(), x.ncols()));
    if ref_dims == 0 {
        return Err(Error::invalid(
            "reference expression has zero numerical rank",
        ));
    }
    let basis = rx.V().subcols(0, ref_dims);
    let reference = multiply(x.as_ref(), basis);
    let query = multiply(y.as_ref(), basis);
    let ref_ranks = ranks(ref_ids);
    let query_ranks = ranks(query_ids);
    let mut anchors = match args.method {
        Method::Rpca => {
            let qx = decomposition(y.as_ref())?;
            let dims = ref_dims.min(rank(&qx, y.nrows(), y.ncols()));
            if dims == 0 {
                return Err(Error::invalid("query expression has zero numerical rank"));
            }
            let qbasis = qx.V().subcols(0, dims);
            let y_ref = multiply(x.as_ref(), qbasis);
            let y_query = multiply(y.as_ref(), qbasis);
            mutual(
                (
                    &unit_rows(reference.as_ref().subcols(0, dims)),
                    &unit_rows(query.as_ref().subcols(0, dims)),
                ),
                (&unit_rows(y_ref.as_ref()), &unit_rows(y_query.as_ref())),
                &ref_ranks,
                &query_ranks,
                args.anchor_k,
            )
        }
        Method::Cca => {
            let a = cell_standardized(x);
            let b = cell_standardized(y);
            let cross = multiply(a.as_ref(), b.transpose());
            let svd = decomposition(cross.as_ref())?;
            let dims = ref_dims.min(rank(&svd, cross.nrows(), cross.ncols()));
            if dims == 0 {
                return Err(Error::invalid("CCA cross-product has zero numerical rank"));
            }
            let left = unit_rows(svd.U().subcols(0, dims));
            let right = unit_rows(svd.V().subcols(0, dims));
            mutual(
                (&left, &right),
                (&left, &right),
                &ref_ranks,
                &query_ranks,
                args.anchor_k,
            )
        }
    };
    if anchors.is_empty() {
        return Err(Error::invalid(
            "no reciprocal reference-query anchors were found",
        ));
    }
    anchors.sort_unstable_by_key(|a| (query_ranks[a.query], ref_ranks[a.reference]));
    let reference = rows(reference.as_ref());
    let query_projected = rows(query.as_ref());
    // Select anchor pairs in anchor-query space. Reference coordinates never
    // participate in discovering neighbors for the correction vector.
    let anchor_points: Vec<_> = anchors
        .iter()
        .map(|a| query_projected[a.query].clone())
        .collect();
    let anchor_ranks: Vec<_> = (0..anchors.len()).collect();
    let mut query = Vec::with_capacity(query_projected.len());
    let mut weights = Vec::with_capacity(query_projected.len());
    for point in &query_projected {
        let near = nearest(point, &anchor_points, &anchor_ranks, args.transfer_k);
        let radius = near.last().expect("nonempty anchor set").distance;
        let mut values: Vec<_> = near
            .iter()
            .map(|hit| {
                let relative = if radius > 0.0 {
                    hit.distance / radius
                } else {
                    0.0
                };
                let anchor = &anchors[hit.index];
                // Both Gaussian locality and weak cross-batch agreement reduce a
                // pair's contribution. Chord distances between unit rows are [0, 2].
                (
                    hit.index,
                    (-0.5 * relative * relative).exp() / (1.0 + anchor.distance),
                )
            })
            .collect();
        let total = values.iter().map(|(_, w)| w).sum::<f64>();
        let mut corrected = point.clone();
        let mut prediction = std::collections::BTreeMap::new();
        for (index, weight) in &mut values {
            *weight /= total;
            let anchor = &anchors[*index];
            *prediction.entry(anchor.reference).or_insert(0.0) += *weight;
            for (d, value) in corrected.iter_mut().enumerate() {
                *value +=
                    *weight * (reference[anchor.reference][d] - query_projected[anchor.query][d]);
            }
        }
        query.push(corrected);
        weights.push(prediction.into_iter().collect());
    }
    Ok(Mapped {
        reference,
        query,
        weights,
        anchors,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rpca_requires_reciprocity_in_both_projections() {
        let reference_pca = vec![vec![0.0], vec![10.0]];
        let query_in_reference = vec![vec![1.0], vec![9.0]];
        let query_pca = vec![vec![0.0], vec![10.0]];
        // Reference cell zero remains near query zero. Reference cell one
        // also prefers query zero in the independently fitted second basis.
        let reference_in_query = vec![vec![1.0], vec![2.0]];
        let anchors = mutual(
            (&reference_pca, &query_in_reference),
            (&reference_in_query, &query_pca),
            &[0, 1],
            &[0, 1],
            1,
        );
        assert_eq!(anchors.len(), 1);
        assert_eq!((anchors[0].reference, anchors[0].query), (0, 0));
        assert_eq!(anchors[0].distance, 1.0);
    }

    #[test]
    fn diagonal_cca_uses_cell_correlations_across_aligned_features() {
        let matrix = Mat::from_fn(2, 3, |row, col| {
            [[1.0, 2.0, 3.0], [7.0, 6.0, 5.0]][row][col]
        });
        let other = Mat::from_fn(2, 3, |row, col| {
            [[2.0, 0.0, -2.0], [-2.0, 0.0, 2.0]][row][col]
        });
        let left = cell_standardized(&matrix);
        let right = cell_standardized(&other);
        let similarity = multiply(left.as_ref(), right.transpose());
        assert_eq!(similarity[(0, 0)], -2.0);
        assert_eq!(similarity[(0, 1)], 2.0);
        assert_eq!(similarity[(1, 0)], 2.0);
        assert_eq!(similarity[(1, 1)], -2.0);
        let svd = decomposition(similarity.as_ref()).unwrap();
        assert_eq!(rank(&svd, 2, 2), 1);
        assert!((svd.S()[0] - 4.0).abs() < 1e-12);
    }
}
