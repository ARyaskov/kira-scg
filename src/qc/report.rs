use std::io::{self, Write};

use crate::filter::FilterConfig;
use crate::types::Cell;

use super::advanced::REASONS;
use super::{AdvancedReport, CellQC};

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

    pub fn write_tsv(&self, writer: impl Write) -> io::Result<()> {
        self.write_tsv_with_advanced(writer, None)
    }

    pub fn write_tsv_with_advanced(
        &self,
        mut writer: impl Write,
        advanced: Option<&AdvancedReport>,
    ) -> io::Result<()> {
        let advanced = advanced.filter(|report| !report.is_empty());
        if advanced.is_some_and(|report| {
            report.cell_reasons.len() != self.cells.len()
                || report.gene_sets.iter().any(|set| {
                    set.input_counts.len() != self.cells.len()
                        || set.input_fractions.len() != self.cells.len()
                })
        }) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "advanced QC and report do not match the cell axis",
            ));
        }
        write!(
            writer,
            "barcode\ttotal_counts\tn_genes_by_counts\tmt_fraction\tpct_counts_mt\tkept\tbelow_min_genes\tabove_max_mt"
        )?;
        if let Some(report) = advanced {
            for (name, _) in REASONS {
                write!(writer, "\t{name}")?;
            }
            for set in &report.gene_sets {
                let name = &set.name;
                write!(writer, "\ttotal_counts_{name}\tpct_counts_{name}")?;
            }
        }
        writeln!(writer)?;
        for (index, cell) in self.cells.iter().enumerate() {
            if cell.id.contains(['\t', '\r', '\n', '"']) {
                write!(writer, "\"{}\"", cell.id.replace('"', "\"\""))?;
            } else {
                writer.write_all(cell.id.as_bytes())?;
            }
            let total = self.metrics.n_counts[index];
            let genes = self.metrics.n_genes[index];
            let fraction = self.metrics.pct_mt[index];
            write!(
                writer,
                "\t{total}\t{genes}\t{fraction}\t{}\t{}\t{}\t{}",
                fraction * 100.0,
                self.kept[index],
                genes < self.filter.min_genes_per_cell,
                fraction > self.filter.max_pct_mt,
            )?;
            if let Some(report) = advanced {
                let flags = report.cell_reasons[index];
                for (_, mask) in REASONS {
                    write!(writer, "\t{}", flags & mask != 0)?;
                }
                for set in &report.gene_sets {
                    let total = set.input_counts[index];
                    let percent = set.input_fractions[index] * 100.0;
                    write!(writer, "\t{total}\t{percent}")?;
                }
            }
            writeln!(writer)?;
        }
        Ok(())
    }
}
