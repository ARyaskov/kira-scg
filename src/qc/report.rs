use std::io::{self, Write};

use crate::filter::FilterConfig;
use crate::types::Cell;

use super::CellQC;

/// QC metrics and filter decisions on the input RNA cells, in input order.
pub struct CellQcReport {
    cells: Vec<Cell>,
    metrics: CellQC,
    kept: Vec<bool>,
    filter: FilterConfig,
}

impl CellQcReport {
    pub(crate) fn new(
        cells: Vec<Cell>,
        metrics: CellQC,
        kept: Vec<bool>,
        filter: FilterConfig,
    ) -> Self {
        Self {
            cells,
            metrics,
            kept,
            filter,
        }
    }

    pub fn write_tsv(&self, mut writer: impl Write) -> io::Result<()> {
        writeln!(
            writer,
            "barcode\ttotal_counts\tn_genes_by_counts\tmt_fraction\tpct_counts_mt\tkept\tbelow_min_genes\tabove_max_mt"
        )?;
        for (index, cell) in self.cells.iter().enumerate() {
            if cell.id.contains(['\t', '\r', '\n', '"']) {
                write!(writer, "\"{}\"", cell.id.replace('"', "\"\""))?;
            } else {
                writer.write_all(cell.id.as_bytes())?;
            }
            let total = self.metrics.n_counts[index];
            let genes = self.metrics.n_genes[index];
            let fraction = self.metrics.pct_mt[index];
            writeln!(
                writer,
                "\t{total}\t{genes}\t{fraction}\t{}\t{}\t{}\t{}",
                fraction * 100.0,
                self.kept[index],
                genes < self.filter.min_genes_per_cell,
                fraction > self.filter.max_pct_mt,
            )?;
        }
        Ok(())
    }
}
