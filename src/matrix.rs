//! Owned canonical CSC. Only the value buffer can change after validation.
//! The upstream immutable matrix can be imported or reconstructed explicitly.
use crate::{Error, Result};
use kira_scio::SoaCscMatrix;

#[derive(Clone, Debug)]
pub struct Matrix {
    genes: usize,
    offsets: Vec<u64>,
    rows: Vec<u32>,
    values: Vec<f32>,
}

impl Matrix {
    pub fn try_from_csc(
        cells: usize,
        genes: usize,
        offsets: Vec<u64>,
        rows: Vec<u32>,
        values: Vec<f32>,
    ) -> Result<Self> {
        Self::check_dims(cells, genes)?;
        if cells.checked_add(1) != Some(offsets.len()) {
            return Err(Error::invalid("incorrect CSC offset count"));
        }
        let matrix = Self {
            genes,
            offsets,
            rows,
            values,
        };
        matrix.validate()?;
        Ok(matrix)
    }

    pub fn check_dims(cells: usize, genes: usize) -> Result<()> {
        SoaCscMatrix::check_dims(cells, genes).map_err(|e| Error::invalid(e.to_string()))
    }

    pub fn validate(&self) -> Result<()> {
        if self.offsets.first() != Some(&0)
            || self.offsets.last() != Some(&(self.rows.len() as u64))
            || !self.offsets.is_sorted()
            || self.rows.iter().any(|&r| r as usize >= self.genes)
            || self
                .offsets
                .windows(2)
                .any(|p| !self.rows[p[0] as usize..p[1] as usize].is_sorted_by(|a, b| a < b))
        {
            return Err(Error::invalid("invalid canonical CSC structure"));
        }
        self.check_values(&self.values)
    }

    fn check_values(&self, values: &[f32]) -> Result<()> {
        if values.len() != self.rows.len() || values.iter().any(|&v| v == 0.0 || !v.is_finite()) {
            return Err(Error::invalid(
                "CSC values must be finite, nonzero and aligned",
            ));
        }
        Ok(())
    }

    pub(crate) fn replace_values(&mut self, values: Vec<f32>) -> Result<()> {
        self.check_values(&values)?;
        self.values = values;
        Ok(())
    }

    pub fn try_from_triplets(
        cells: usize,
        genes: usize,
        triplets: Vec<(u32, u32, f32)>,
    ) -> Result<(Self, usize)> {
        let (source, merged) = SoaCscMatrix::try_from_triplets(cells, genes, triplets)
            .map_err(|e| Error::invalid(e.to_string()))?;
        Ok((source.into(), merged))
    }
    pub fn n_cells(&self) -> usize {
        self.offsets.len() - 1
    }
    pub fn n_genes(&self) -> usize {
        self.genes
    }
    pub fn col_ptr(&self) -> &[u64] {
        &self.offsets
    }
    pub fn row_idx(&self) -> &[u32] {
        &self.rows
    }
    pub fn values(&self) -> &[f32] {
        &self.values
    }
}

impl From<SoaCscMatrix> for Matrix {
    fn from(source: SoaCscMatrix) -> Self {
        Self {
            genes: source.n_genes(),
            offsets: source.col_ptr().to_vec(),
            rows: source.row_idx().to_vec(),
            values: source.values().to_vec(),
        }
    }
}

impl TryFrom<Matrix> for SoaCscMatrix {
    type Error = Error;
    fn try_from(source: Matrix) -> Result<Self> {
        Self::try_from_csc(
            source.n_cells(),
            source.genes,
            source.offsets,
            source.rows,
            source.values,
        )
        .map_err(|e| Error::invalid(e.to_string()))
    }
}
