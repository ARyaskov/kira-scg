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

    let eligible = groups
        .groups()
        .iter()
        .filter(|group| group.size >= config.min_cells)
        .count();
    let excluded_small_groups = groups.groups().len() - eligible;
    if eligible == 0 {
        return Err(Error::invalid(
            "no pseudobulk groups satisfy the minimum cell count",
        ));
    }
    let dense = prefer_dense(dataset.n_genes(), eligible, dataset.nnz());
    let mut accumulators: Vec<_> = groups
        .groups()
        .iter()
        .map(|group| {
            (group.size >= config.min_cells)
                .then(|| SampleAccumulator::new(dataset.n_genes(), dense))
        })
        .collect();
    let mut unassigned_cells = 0;
    for (cell, assignment) in groups.iter().enumerate() {
        let Some(group) = assignment else {
            unassigned_cells += 1;
            continue;
        };
        let Some(acc) = &mut accumulators[group] else {
            continue;
        };
        let sample_id = code_at(sample, cell).ok_or_else(|| {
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
            let entry = acc.counts.entry(gene);
            *entry = entry.checked_add(counts[position]).ok_or_else(|| {
                Error::invalid(format!(
                    "pseudobulk gene count overflow for {}",
                    dataset.genes()[gene].id
                ))
            })?;
        }
    }
    let mut samples = Vec::with_capacity(eligible);
    for (id, (acc, group)) in accumulators.into_iter().zip(groups.groups()).enumerate() {
        let Some(acc) = acc else { continue };
        let counts = acc.counts.into_sorted();
        let library_size = counts.iter().try_fold(0u64, |sum, &(_, count)| {
            sum.checked_add(count)
                .ok_or_else(|| Error::invalid("pseudobulk library size overflow"))
        })?;
        let mut sample_ids: Vec<_> = acc
            .sample_ids
            .into_iter()
            .map(|code| sample.categories()[code].clone())
            .collect();
        sample_ids.sort_unstable();
        samples.push(PseudobulkSample {
            id: format!("pseudobulk_{}", id + 1),
            labels: group.labels.clone(),
            n_cells: group.size,
            library_size,
            sample_ids,
            donor: donor
                .zip(acc.donor)
                .map(|(col, code)| col.categories()[code].clone()),
            condition: condition
                .zip(acc.condition)
                .map(|(col, code)| col.categories()[code].clone()),
            counts,
        });
    }
    Ok(Pseudobulk {
        n_genes: dataset.n_genes(),
        samples,
        unassigned_cells,
        excluded_small_groups,
    })
}

const MAX_DENSE_BYTES: usize = 4 * 1024 * 1024;

fn prefer_dense(genes: usize, groups: usize, nnz: usize) -> bool {
    genes
        .checked_mul(groups)
        .is_some_and(|size| size <= MAX_DENSE_BYTES / size_of::<u64>() && size <= nnz)
}

enum CountBuffer {
    Dense(Vec<u64>),
    Sparse(HashMap<usize, u64>),
}

impl CountBuffer {
    fn entry(&mut self, gene: usize) -> &mut u64 {
        match self {
            Self::Dense(counts) => &mut counts[gene],
            Self::Sparse(counts) => counts.entry(gene).or_default(),
        }
    }

    fn into_sorted(self) -> Vec<(usize, u64)> {
        match self {
            Self::Dense(counts) => counts
                .into_iter()
                .enumerate()
                .filter(|&(_, count)| count != 0)
                .collect(),
            Self::Sparse(counts) => {
                let mut counts: Vec<_> = counts.into_iter().collect();
                counts.sort_unstable_by_key(|&(gene, _)| gene);
                counts
            }
        }
    }
}

struct SampleAccumulator {
    counts: CountBuffer,
    sample_ids: BTreeSet<usize>,
    donor: Option<usize>,
    condition: Option<usize>,
}

impl SampleAccumulator {
    fn new(genes: usize, dense: bool) -> Self {
        Self {
            counts: if dense {
                CountBuffer::Dense(vec![0; genes])
            } else {
                CountBuffer::Sparse(HashMap::new())
            },
            sample_ids: BTreeSet::new(),
            donor: None,
            condition: None,
        }
    }
}

fn code_at(column: &Categorical, cell: usize) -> Option<usize> {
    let code = usize::try_from(column.codes()[cell]).ok()?;
    (!column.categories()[code].is_empty()).then_some(code)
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

fn assign_annotation(
    column: Option<&Categorical>,
    cell: usize,
    saved: &mut Option<usize>,
    field: &str,
    group: &[String],
) -> Result<()> {
    let Some(column) = column else {
        return Ok(());
    };
    let value = code_at(column, cell);
    if value.is_none() || (saved.is_some() && *saved != value) {
        return Err(Error::invalid(format!(
            "missing or inconsistent {field} in pseudobulk group {group:?}"
        )));
    }
    *saved = value;
    Ok(())
}
