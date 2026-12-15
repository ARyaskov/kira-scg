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
    pub lineage: Vec<String>,
    /// Isotonic reliability from independent labeled margins, when supplied.
    pub confidence: Option<f64>,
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
    pub hierarchical: bool,
    pub calibration: Vec<Calibration>,
    pub min_confidence: Option<f64>,
}
impl Default for Evidence {
    fn default() -> Self {
        Self {
            min_detection: 0.05,
            min_score: 0.05,
            min_margin: 0.02,
            rename: BTreeMap::new(),
            hierarchical: true,
            calibration: Vec::new(),
            min_confidence: None,
        }
    }
}

/// A held-out prediction for a frozen signature panel and scoring policy.
#[derive(Serialize, Deserialize, Debug, Clone)]
#[serde(deny_unknown_fields)]
pub struct Calibration {
    pub margin: f64,
    pub correct: bool,
}

struct Reliability(Vec<(f64, usize, usize)>);

impl Reliability {
    fn fit(policy: &Evidence) -> Result<Self> {
        let mut samples = policy.calibration.clone();
        if samples
            .iter()
            .any(|s| !s.margin.is_finite() || s.margin < 0.)
            || policy
                .min_confidence
                .is_some_and(|p| !(0.0..=1.).contains(&p) || samples.is_empty())
        {
            return Err(Error::invalid(
                "confidence requires held-out nonnegative margins and a threshold in [0,1]",
            ));
        }
        samples.sort_by(|a, b| a.margin.total_cmp(&b.margin));
        let mut blocks: Vec<(f64, usize, usize)> = Vec::new();
        // Pool tied observations first, then merge adjacent violations.
        for ties in samples.chunk_by(|a, b| a.margin == b.margin) {
            let mut correct = ties.iter().filter(|s| s.correct).count();
            let mut count = ties.len();
            while let Some(&(_, hits, n)) = blocks.last() {
                if hits as f64 / n as f64 <= correct as f64 / count as f64 {
                    break;
                }
                blocks.pop();
                correct += hits;
                count += n;
            }
            blocks.push((ties[0].margin, correct, count));
        }
        Ok(Self(blocks))
    }
    fn predict(&self, margin: f64) -> Option<f64> {
        let idx = self.0.partition_point(|b| b.0 < margin);
        self.0
            .get(idx)
            .or_else(|| self.0.last())
            .map(|b| b.1 as f64 / b.2 as f64)
    }
}

type Candidate = (AnnotationResult, usize);

fn choose(
    mut candidates: Vec<Candidate>,
    policy: &Evidence,
    reliability: &Reliability,
) -> AnnotationResult {
    candidates.sort_by(|a, b| b.0.score.total_cmp(&a.0.score));
    let supported = |c: &Candidate| c.0.supporting.len() >= c.1 && c.0.score >= policy.min_score;
    // Only labels with a signature can gate descent. Other ancestors act as
    // grouping nodes and inherit their strongest supported descendant score.
    let allowed: BTreeSet<_> = candidates
        .iter()
        .filter(|c| supported(c))
        .map(|c| c.0.candidate.as_str())
        .collect();
    let defined: BTreeSet<_> = candidates.iter().map(|c| c.0.candidate.as_str()).collect();
    let mut eligible: Vec<_> = candidates
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            supported(c)
                && (!policy.hierarchical
                    || c.0
                        .lineage
                        .iter()
                        .all(|l| !defined.contains(l.as_str()) || allowed.contains(l.as_str())))
        })
        .map(|(i, _)| i)
        .collect();
    let mut winner = None;
    let mut gap = f64::INFINITY;
    let mut second = 0.;
    let mut ambiguous = false;
    let mut depth = 0;
    while let Some(&best) = eligible.first() {
        let node = |i: usize| {
            if policy.hierarchical {
                &candidates[i].0.lineage[depth]
            } else {
                &candidates[i].0.candidate
            }
        };
        let label = node(best);
        let runner = eligible
            .iter()
            .find(|&&i| node(i) != label)
            .map_or(0., |&i| candidates[i].0.score.max(0.));
        let margin = candidates[best].0.score - runner;
        if margin <= policy.min_margin {
            ambiguous = true;
            if winner.is_none() {
                gap = margin;
                second = runner;
            }
            break;
        }
        if margin < gap {
            gap = margin;
            second = runner;
        }
        if let Some(&index) = eligible
            .iter()
            .find(|&&i| &candidates[i].0.candidate == label)
        {
            winner = Some(index);
        }
        if !policy.hierarchical {
            break;
        }
        eligible.retain(|&i| node(i) == label && candidates[i].0.lineage.len() > depth + 1);
        depth += 1;
    }
    let index = winner.or_else(|| eligible.first().copied()).unwrap_or(0);
    let mut r = candidates.swap_remove(index).0;
    if gap.is_finite() {
        r.margin = gap;
        r.second = second;
    }
    if let Some(name) = policy.rename.get(&r.cluster) {
        r.cell_type = name.clone();
        r.status = "manual";
        r.parent = None;
        r.lineage.clear();
    } else if winner.is_some() {
        r.confidence = reliability.predict(r.margin);
        if policy
            .min_confidence
            .zip(r.confidence)
            .is_some_and(|(min, p)| p < min)
        {
            r.status = "low_confidence";
        } else {
            r.cell_type = r.candidate.clone();
            r.status = if ambiguous { "parent" } else { "assigned" };
        }
    } else if ambiguous {
        r.status = "ambiguous";
    }
    r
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
    let mut resolved = BTreeSet::new();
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
            if !resolved.insert((&s.label, i)) {
                return Err(Error::invalid("duplicate resolved marker in signature"));
            }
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
    let reliability = Reliability::fit(policy)?;
    let mut paths = BTreeMap::new();
    for &label in signatures_by_type.keys() {
        let mut path = vec![label.to_string()];
        let mut current = label;
        while let Some(parent) = signatures_by_type
            .get(current)
            .and_then(|set| set[0].0.parent.as_deref())
        {
            if parent.trim().is_empty() || path.iter().any(|s| s == parent) {
                return Err(Error::invalid(
                    "empty parent or cyclic annotation hierarchy",
                ));
            }
            path.push(parent.to_owned());
            current = parent;
        }
        path.reverse();
        paths.insert(label, path);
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
    let mut peaks = vec![0f64; data.n_genes()];
    for (n, counts) in groups.values() {
        for (&g, &(_, sum)) in counts {
            peaks[g] = peaks[g].max(sum / *n as f64);
        }
    }
    let mut results = Vec::new();
    for (cluster, (size, counts)) in groups {
        let mut candidates = Vec::new();
        for (&label, markers) in &signatures_by_type {
            let mut result = AnnotationResult {
                cluster,
                lineage: paths[label].clone(),
                confidence: None,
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
                    // A marker enriched in two related groups should contribute
                    // less to the group where it is only weakly expressed.
                    let specificity = if policy.hierarchical {
                        mean / peaks[g].max(mean)
                    } else {
                        1.
                    };
                    result.score += s.weight * detected.sqrt() * enrichment * specificity;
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
        results.push(choose(candidates, policy, &reliability));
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

    #[test]
    fn hierarchy_requires_supported_ancestors_and_can_stop_at_a_parent() {
        let mut d = crate::input::load(Path::new("tests/fixtures/clean_10x"))
            .unwrap()
            .dataset;
        crate::pipeline::run_normalization(
            &mut d,
            crate::normalize::NormalizeConfig { scale_factor: 1e4 },
            false,
        )
        .unwrap();
        let marker = |label: &str, parent: Option<&str>, gene: &str| Signature {
            label: label.into(),
            gene: gene.into(),
            weight: 1.,
            min_evidence: 1,
            parent: parent.map(String::from),
            species: None,
            source: None,
        };
        let mut panel = vec![
            marker("root", None, "GeneA"),
            marker("leaf", Some("root"), "GeneA"),
        ];
        let run = |s: &[Signature]| {
            score(&d, &[3, 3, 1, 1], s, &Evidence::default()).map(|v| v.into_iter().last().unwrap())
        };
        assert_eq!(run(&panel).unwrap().cell_type, "leaf");
        panel.push(marker("other", Some("root"), "GeneA"));
        let result = run(&panel).unwrap();
        assert_eq!(
            (result.cell_type.as_str(), result.status),
            ("root", "parent")
        );
        panel[0].gene = "absent".into();
        assert_eq!(run(&panel).unwrap().status, "unknown");
        panel[0].parent = Some("leaf".into());
        assert!(run(&panel).is_err());
    }

    #[test]
    fn reliability_pools_violations_and_equal_margins() {
        let mut policy = Evidence {
            min_confidence: Some(0.8),
            ..Default::default()
        };
        assert!(Reliability::fit(&policy).is_err());
        policy.calibration = [(0.3, true), (0.1, true), (0.2, false), (0.2, false)]
            .into_iter()
            .map(|(margin, correct)| Calibration { margin, correct })
            .collect();
        let curve = Reliability::fit(&policy).unwrap();
        assert_eq!(curve.predict(0.1), Some(1. / 3.));
        assert_eq!(curve.predict(0.2), Some(1. / 3.));
        assert_eq!(curve.predict(0.4), Some(1.));
    }
}
