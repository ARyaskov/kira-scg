//! Evidence scores on log-normalized expression. Scores are not probabilities.
use crate::{
    Error, Result,
    stats::cell_entries,
    types::{Dataset, ExpressionScale},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

/// One signed marker per record. Negative weights penalize conflicting evidence.
#[derive(Serialize, Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct Signature {
    pub label: String,
    pub gene: String,
    pub weight: f64,
    pub min_evidence: usize,
    #[serde(default)]
    pub parent: Option<String>,
    #[serde(default)]
    pub species: Option<String>,
    #[serde(default)]
    pub source: Option<String>,
}
pub fn read(path: &Path) -> Result<Vec<Signature>> {
    let file = std::fs::File::open(path).map_err(|e| Error::io(path, e))?;
    if path.extension().is_some_and(|e| e == "json") {
        return serde_json::from_reader(file).map_err(|e| Error::invalid(e.to_string()));
    }
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(file)
        .deserialize()
        .map(|v| v.map_err(|e| Error::invalid(e.to_string())))
        .collect()
}
#[derive(Debug, Serialize)]
pub struct AnnotationResult {
    pub cluster: u32,
    pub cell_type: String,
    pub parent: Option<String>,
    pub candidate: String,
    pub score: f64,
    pub second: f64,
    pub margin: f64,
    pub supporting: Vec<String>,
    pub conflicting: Vec<String>,
    pub missing: Vec<String>,
    pub status: &'static str,
}
#[derive(Serialize, Deserialize, Debug, Clone)]
#[serde(default, deny_unknown_fields)]
pub struct Evidence {
    pub min_detection: f64,
    pub min_score: f64,
    pub min_margin: f64,
    pub rename: BTreeMap<u32, String>,
}
impl Default for Evidence {
    fn default() -> Self {
        Self {
            min_detection: 0.05,
            min_score: 0.05,
            min_margin: 0.02,
            rename: BTreeMap::new(),
        }
    }
}

/// For per-cell scores pass unique labels. Duplicate symbols must be resolved
/// to feature IDs. Only signature genes enter the group accumulators.
pub fn score(
    data: &Dataset,
    labels: &[u32],
    signatures: &[Signature],
    policy: &Evidence,
) -> Result<Vec<AnnotationResult>> {
    if labels.len() != data.n_cells()
        || labels.is_empty()
        || signatures.is_empty()
        || !matches!(
            data.expression().scale,
            ExpressionScale::Log1pNormalized { .. }
        )
        || !(0.0..=1.).contains(&policy.min_detection)
        || !policy.min_margin.is_finite()
        || policy.min_margin < 0.
        || !policy.min_score.is_finite()
    {
        return Err(Error::invalid(
            "annotation needs log-normalized cells, aligned labels, signatures and finite evidence thresholds",
        ));
    }
    let mut ids = BTreeMap::new();
    let mut symbols = BTreeMap::new();
    for (i, g) in data.genes().iter().enumerate() {
        ids.insert(g.id.as_ref(), i);
        symbols
            .entry(g.name.as_ref())
            .and_modify(|slot| *slot = None)
            .or_insert(Some(i));
    }
    let mut signatures_by_type = BTreeMap::<&str, Vec<(&Signature, Option<usize>)>>::new();
    let mut selected = BTreeSet::new();
    let mut seen = BTreeSet::new();
    for s in signatures {
        if s.label.trim().is_empty()
            || s.gene.trim().is_empty()
            || !s.weight.is_finite()
            || s.weight == 0.
            || s.min_evidence == 0
            || !seen.insert((&s.label, &s.gene))
        {
            return Err(Error::invalid("invalid or duplicate signature marker"));
        }
        let i = ids
            .get(s.gene.as_str())
            .copied()
            .or_else(|| symbols.get(s.gene.as_str()).copied().flatten());
        if let Some(i) = i {
            selected.insert(i);
        }
        let set = signatures_by_type.entry(&s.label).or_default();
        if set.first().is_some_and(|(r, _)| {
            r.min_evidence != s.min_evidence || r.parent != s.parent || r.species != s.species
        }) {
            return Err(Error::invalid("inconsistent signature metadata"));
        }
        set.push((s, i));
    }
    let mut totals = vec![0.; data.n_genes()];
    let mut groups = BTreeMap::<u32, (usize, BTreeMap<usize, (usize, f64)>)>::new();
    for (cell, &label) in labels.iter().enumerate() {
        let (n, counts) = groups.entry(label).or_default();
        *n += 1;
        for (g, p) in cell_entries(data.matrix(), cell) {
            if selected.contains(&g) {
                let v = f64::from(data.matrix().values()[p]);
                let e = counts.entry(g).or_default();
                e.0 += 1;
                e.1 += v;
                totals[g] += v;
            }
        }
    }
    let mut results = Vec::new();
    for (cluster, (size, counts)) in groups {
        let mut candidates = Vec::new();
        for (&label, markers) in &signatures_by_type {
            let mut result = AnnotationResult {
                cluster,
                cell_type: "Unknown".into(),
                candidate: label.into(),
                parent: markers[0].0.parent.clone(),
                score: 0.,
                second: 0.,
                margin: 0.,
                supporting: vec![],
                conflicting: vec![],
                missing: vec![],
                status: "unknown",
            };
            let mut total = 0.;
            for &(s, idx) in markers {
                total += s.weight.abs();
                let Some(g) = idx else {
                    result.missing.push(s.gene.clone());
                    continue;
                };
                let (hits, sum) = counts.get(&g).copied().unwrap_or_default();
                let detected = hits as f64 / size as f64;
                let mean = sum / size as f64;
                let other = (totals[g] - sum).max(0.) / (labels.len() - size).max(1) as f64;
                let enrichment = (mean - other).max(0.) / (mean + other + 1e-9);
                if hits > 0 && detected >= policy.min_detection && enrichment > 0. {
                    result.score += s.weight * detected.sqrt() * enrichment;
                    if s.weight > 0. {
                        result.supporting.push(s.gene.clone())
                    } else {
                        result.conflicting.push(s.gene.clone())
                    }
                }
            }
            if !total.is_finite() {
                return Err(Error::invalid("signature weight overflow"));
            }
            result.score /= total;
            candidates.push((result, markers[0].0.min_evidence));
        }
        candidates.sort_by(|a, b| b.0.score.total_cmp(&a.0.score));
        let mut it = candidates.into_iter();
        let (mut r, min) = it.next().ok_or_else(|| Error::invalid("no signatures"))?;
        r.second = it.next().map_or(0., |s| s.0.score);
        r.margin = r.score - r.second;
        if let Some(name) = policy.rename.get(&cluster) {
            r.cell_type = name.clone();
            r.status = "manual";
            r.parent = None;
        } else if r.supporting.len() >= min && r.score >= policy.min_score {
            if r.margin <= policy.min_margin {
                r.status = "ambiguous";
            } else {
                r.cell_type = r.candidate.clone();
                r.status = "assigned";
            }
        }
        results.push(r);
    }
    Ok(results)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn evidence_can_abstain() {
        let mut d = crate::input::load(Path::new("tests/fixtures/clean_10x"))
            .unwrap()
            .dataset;
        crate::pipeline::run_normalization(
            &mut d,
            crate::normalize::NormalizeConfig { scale_factor: 1e4 },
            false,
        )
        .unwrap();
        let mut s = vec![Signature {
            label: "A".into(),
            gene: "GeneA".into(),
            weight: 1.,
            min_evidence: 1,
            parent: None,
            species: None,
            source: None,
        }];
        let run = |s: &[Signature]| score(&d, &[3, 3, 1, 1], s, &Evidence::default()).unwrap();
        let r = run(&s);
        assert_eq!(r[0].status, "unknown");
        assert_eq!(r[1].cell_type, "A");
        s.push(Signature {
            label: "B".into(),
            ..s[0].clone()
        });
        assert_eq!(run(&s)[1].status, "ambiguous");
        assert_eq!(
            read(Path::new("signatures/human_pbmc.tsv"))
                .unwrap()
                .iter()
                .map(|m| &m.label)
                .collect::<BTreeSet<_>>()
                .len(),
            9
        );
    }
}
