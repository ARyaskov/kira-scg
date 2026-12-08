//! Exact raw-count aggregation by categorical metadata groups.

use std::collections::{BTreeSet, HashMap};

use serde::Serialize;

use crate::metadata::{Categorical, Column, GroupAssignments};
use crate::stats::cell_entries;
use crate::types::{Dataset, ExpressionScale, RawCounts};
use crate::{Error, Result};

#[derive(Clone, Debug, Serialize)]
pub struct PseudobulkConfig {
    pub min_cells: usize,
    pub sample_column: String,
    pub donor_column: Option<String>,
    pub condition_column: Option<String>,
    pub allow_mixed_samples: bool,
}

impl Default for PseudobulkConfig {
    fn default() -> Self {
        Self {
            min_cells: 1,
            sample_column: "sample_id".to_owned(),
            donor_column: None,
            condition_column: None,
            allow_mixed_samples: false,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct PseudobulkSample {
    pub id: String,
    pub labels: Vec<String>,
    pub n_cells: usize,
    pub library_size: u64,
    pub sample_ids: Vec<String>,
    pub donor: Option<String>,
    pub condition: Option<String>,
    /// Nonzero (gene index, exact count) pairs in increasing gene order.
    #[serde(skip)]
    pub counts: Vec<(usize, u64)>,
}

#[derive(Debug, Serialize)]
pub struct Pseudobulk {
    pub n_genes: usize,
    pub unassigned_cells: usize,
    pub excluded_small_groups: usize,
    pub samples: Vec<PseudobulkSample>,
}

impl Pseudobulk {
    pub fn nnz(&self) -> usize {
        self.samples.iter().map(|sample| sample.counts.len()).sum()
    }
}

/// Aggregate raw integer counts for assignments aligned to the dataset's cell axis.
pub fn aggregate(
    dataset: &Dataset,
    groups: &GroupAssignments,
    config: &PseudobulkConfig,
) -> Result<Pseudobulk> {
    if dataset.expression().scale != ExpressionScale::RawIntegerCounts {
        return Err(Error::invalid(
            "pseudobulk requires raw integer count expression",
        ));
    }
    let Some(RawCounts::Integer(counts)) = dataset.raw_counts() else {
        return Err(Error::invalid(
            "pseudobulk requires retained exact integer counts",
        ));
    };
    if dataset.n_cells() != groups.n_cells() || config.min_cells == 0 {
        return Err(Error::invalid(
            "invalid pseudobulk group axis or minimum cell count",
        ));
    }
    let sample = categorical(dataset, &config.sample_column)?;
    let donor = optional_categorical(dataset, config.donor_column.as_deref(), "donor_id")?;
    let condition = optional_categorical(dataset, config.condition_column.as_deref(), "condition")?;

    let mut accumulators: Vec<_> = groups
        .groups()
        .iter()
        .map(|group| (group.size >= config.min_cells).then(SampleAccumulator::default))
        .collect();
    let excluded_small_groups = accumulators.iter().filter(|acc| acc.is_none()).count();
    if excluded_small_groups == accumulators.len() {
        return Err(Error::invalid(
            "no pseudobulk groups satisfy the minimum cell count",
        ));
    }
    let mut unassigned_cells = 0;
    for (cell, assignment) in groups.iter().enumerate() {
        let Some(group) = assignment else {
            unassigned_cells += 1;
            continue;
        };
        let Some(acc) = &mut accumulators[group] else {
            continue;
        };
        let sample_id = sample
            .value(cell)
            .filter(|value| !value.is_empty())
            .ok_or_else(|| {
                Error::invalid(format!(
                    "missing sample identity for cell {}",
                    dataset.cells()[cell].id
                ))
            })?;
        acc.sample_ids.insert(sample_id);
        if acc.sample_ids.len() > 1 && !config.allow_mixed_samples {
            return Err(Error::invalid(format!(
                "pseudobulk group {:?} combines multiple biological samples; group by the sample column or explicitly allow pooling",
                groups.groups()[group].labels
            )));
        }
        assign_annotation(
            donor,
            cell,
            &mut acc.donor,
            "donor",
            &groups.groups()[group].labels,
        )?;
        assign_annotation(
            condition,
            cell,
            &mut acc.condition,
            "condition",
            &groups.groups()[group].labels,
        )?;
        for (gene, position) in cell_entries(dataset.matrix(), cell) {
            let count = counts[position];
            let entry = acc.counts.entry(gene).or_default();
            *entry = entry.checked_add(count).ok_or_else(|| {
                Error::invalid(format!(
                    "pseudobulk gene count overflow for {}",
                    dataset.genes()[gene].id
                ))
            })?;
            acc.library_size = acc
                .library_size
                .checked_add(count)
                .ok_or_else(|| Error::invalid("pseudobulk library size overflow"))?;
        }
    }
    let samples = accumulators
        .into_iter()
        .zip(groups.groups())
        .enumerate()
        .filter_map(|(id, (acc, group))| {
            acc.map(|acc| {
                let mut counts: Vec<_> = acc.counts.into_iter().collect();
                counts.sort_unstable_by_key(|&(gene, _)| gene);
                PseudobulkSample {
                    id: format!("pseudobulk_{}", id + 1),
                    labels: group.labels.clone(),
                    n_cells: group.size,
                    library_size: acc.library_size,
                    sample_ids: acc.sample_ids.into_iter().map(str::to_owned).collect(),
                    donor: acc.donor.map(str::to_owned),
                    condition: acc.condition.map(str::to_owned),
                    counts,
                }
            })
        })
        .collect();
    Ok(Pseudobulk {
        n_genes: dataset.n_genes(),
        samples,
        unassigned_cells,
        excluded_small_groups,
    })
}

#[derive(Default)]
struct SampleAccumulator<'a> {
    counts: HashMap<usize, u64>,
    library_size: u64,
    sample_ids: BTreeSet<&'a str>,
    donor: Option<&'a str>,
    condition: Option<&'a str>,
}

fn categorical<'a>(dataset: &'a Dataset, name: &str) -> Result<&'a Categorical> {
    match dataset.cell_metadata().column(name) {
        Some(Column::Categorical(column)) => Ok(column),
        _ => Err(Error::invalid(format!(
            "pseudobulk requires categorical metadata column {name}"
        ))),
    }
}

fn optional_categorical<'a>(
    dataset: &'a Dataset,
    requested: Option<&str>,
    default: &str,
) -> Result<Option<&'a Categorical>> {
    match requested.or_else(|| dataset.cell_metadata().column(default).map(|_| default)) {
        Some(name) => categorical(dataset, name).map(Some),
        None => Ok(None),
    }
}

fn assign_annotation<'a>(
    column: Option<&'a Categorical>,
    cell: usize,
    saved: &mut Option<&'a str>,
    field: &str,
    group: &[String],
) -> Result<()> {
    let Some(column) = column else {
        return Ok(());
    };
    let value = column.value(cell).filter(|value| !value.is_empty());
    if value.is_none() || (saved.is_some() && *saved != value) {
        return Err(Error::invalid(format!(
            "missing or inconsistent {field} in pseudobulk group {group:?}"
        )));
    }
    *saved = value;
    Ok(())
}
