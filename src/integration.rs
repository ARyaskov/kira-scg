use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap, HashMap, HashSet};
use std::fs::File;
use std::path::{Path, PathBuf};

use crate::output::{prepare_output_files, write_atomic};
use crate::{Error, Result};

/// Align query batches to a fixed reference and transfer reference annotations.
#[derive(clap::Args, Debug, Clone)]
pub struct Args {
    /// TSV with batch_id, cell_id and shared numeric coordinate columns
    #[arg(long)]
    pub input: PathBuf,
    /// TSV with batch_id, cell_id and label columns
    #[arg(long)]
    pub metadata: PathBuf,
    /// Batch to use as the fixed reference
    #[arg(long)]
    pub reference_batch: String,
    /// Directory for corrected coordinates and labels
    #[arg(long)]
    pub out_dir: PathBuf,
    /// Maximum cross-batch neighbor rank for mutual anchors
    #[arg(long, default_value_t = 10)]
    pub anchor_k: usize,
    /// Maximum number of labeled reference neighbors used to vote
    #[arg(long, default_value_t = 15)]
    pub transfer_k: usize,
    /// Minimum empirically calibrated confidence to accept a label
    #[arg(long, default_value_t = 0.65)]
    pub min_confidence: f64,
}

type CellKey = (String, String);

struct Coordinates {
    names: Vec<String>,
    cells: Vec<CellKey>,
    points: Vec<Vec<f64>>,
}

type Labels = HashMap<CellKey, String>;

pub fn run(args: Args) -> Result<()> {
    if args.anchor_k == 0 || args.transfer_k == 0 {
        return Err(Error::invalid("neighbor ranks must be positive"));
    }
    if !(0.0..=1.0).contains(&args.min_confidence) {
        return Err(Error::invalid("minimum confidence must be in [0, 1]"));
    }

    let input = read_coordinates(&args.input)?;
    let labels = read_labels(&args.metadata, &input)?;
    let mut batches: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (row, (batch, _)) in input.cells.iter().enumerate() {
        batches.entry(batch).or_default().push(row);
    }
    let reference = batches
        .remove(args.reference_batch.as_str())
        .ok_or_else(|| Error::invalid("reference batch has no cells in the coordinate table"))?;
    if batches.is_empty() {
        return Err(Error::invalid("integration needs at least one query batch"));
    }
    // Stable keys resolve distance ties independently of input row order.
    let sort_batch = |rows: &mut Vec<usize>| rows.sort_unstable_by_key(|&row| &input.cells[row].1);
    let mut reference = reference;
    sort_batch(&mut reference);
    let transfer = Transfer::calibrate(&input, &reference, &labels, args.transfer_k)?;
    let mut corrected = input.points.clone();
    let mut calls = vec![Call::rejected("no_anchor_support", 0.0); input.cells.len()];
    for &row in &reference {
        calls[row] = match labels.get(&input.cells[row]) {
            Some(label) if !label.is_empty() => Call {
                label,
                confidence: 1.0,
                status: "reference",
            },
            _ => Call::rejected("reference_unlabeled", 0.0),
        };
    }

    for rows in batches.values_mut() {
        sort_batch(rows);
        let query: Vec<_> = rows
            .iter()
            .map(|&row| input.points[row].as_slice())
            .collect();
        let target: Vec<_> = reference
            .iter()
            .map(|&row| input.points[row].as_slice())
            .collect();
        let anchors = find_anchors(&query, &target, args.anchor_k);
        for &row in rows.iter() {
            if let Some(point) = correct(&input.points[row], &anchors, args.anchor_k) {
                calls[row] = transfer.predict(&point, args.min_confidence);
                corrected[row] = point;
            }
        }
    }
    write_outputs(&args, &input, &corrected, &calls)
}

fn table(path: &Path) -> Result<csv::Reader<File>> {
    let file = File::open(path).map_err(|error| Error::io(path, error))?;
    Ok(csv::ReaderBuilder::new().delimiter(b'\t').from_reader(file))
}

fn table_error(path: &Path, error: csv::Error) -> Error {
    Error::tsv(path, error.to_string())
}

fn read_key(path: &Path, record: &csv::StringRecord) -> Result<CellKey> {
    if record[0].trim().is_empty() || record[1].trim().is_empty() {
        return Err(Error::tsv(path, "batch_id and cell_id must be nonempty"));
    }
    Ok((record[0].to_owned(), record[1].to_owned()))
}

fn read_coordinates(path: &Path) -> Result<Coordinates> {
    let mut reader = table(path)?;
    let header = reader.headers().map_err(|error| table_error(path, error))?;
    let unique: HashSet<_> = header.iter().collect();
    if header.len() < 3
        || header.get(0) != Some("batch_id")
        || header.get(1) != Some("cell_id")
        || header
            .iter()
            .any(|name| name.trim().is_empty() || name == "id")
        || unique.len() != header.len()
    {
        return Err(Error::tsv(
            path,
            "expected batch_id, cell_id and unique named numeric columns excluding id",
        ));
    }
    let names = header.iter().skip(2).map(str::to_owned).collect();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    let mut keys = HashSet::new();
    for record in reader.records() {
        let record = record.map_err(|error| table_error(path, error))?;
        let key = read_key(path, &record)?;
        if !keys.insert(key.clone()) {
            return Err(Error::tsv(path, format!("duplicate cell key {key:?}")));
        }
        let point: Result<Vec<_>> = record
            .iter()
            .skip(2)
            .map(|value| {
                value
                    .parse::<f64>()
                    .ok()
                    .filter(|number| {
                        number.is_finite() && number.abs() <= f64::from(f32::MAX) / 4.0
                    })
                    .ok_or_else(|| {
                        Error::tsv(path, format!("invalid coordinate {value:?} for {key:?}"))
                    })
            })
            .collect();
        cells.push(key);
        points.push(point?);
    }
    Ok(Coordinates {
        names,
        cells,
        points,
    })
}

fn read_labels(path: &Path, coordinates: &Coordinates) -> Result<Labels> {
    let mut reader = table(path)?;
    let header = reader.headers().map_err(|error| table_error(path, error))?;
    if !header.iter().eq(["batch_id", "cell_id", "label"]) {
        return Err(Error::tsv(
            path,
            "expected batch_id, cell_id and label columns",
        ));
    }
    let keys: HashSet<_> = coordinates.cells.iter().collect();
    let mut labels = HashMap::new();
    for record in reader.records() {
        let record = record.map_err(|error| table_error(path, error))?;
        let key = read_key(path, &record)?;
        if !keys.contains(&key) {
            return Err(Error::tsv(path, format!("unknown cell key {key:?}")));
        }
        if labels
            .insert(key.clone(), record[2].trim().to_owned())
            .is_some()
        {
            return Err(Error::tsv(path, format!("duplicate cell key {key:?}")));
        }
    }
    Ok(labels)
}

#[derive(Clone, Copy)]
struct Neighbor {
    index: usize,
    distance: f64,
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
            .then(self.index.cmp(&other.index))
    }
}

fn distance(left: &[f64], right: &[f64]) -> f64 {
    left.iter()
        .zip(right)
        .map(|(&a, &b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}

fn nearest(
    point: &[f64],
    candidates: &[&[f64]],
    count: usize,
    skip: Option<usize>,
) -> Vec<Neighbor> {
    let count = count.min(candidates.len());
    let mut ranked = BinaryHeap::with_capacity(count);
    for (index, other) in candidates.iter().enumerate() {
        if skip == Some(index) {
            continue;
        }
        let neighbor = Neighbor {
            index,
            distance: distance(point, other),
        };
        if ranked.len() < count {
            ranked.push(neighbor);
        } else if let Some(mut worst) = ranked.peek_mut()
            && neighbor < *worst
        {
            *worst = neighbor;
        }
    }
    ranked.into_sorted_vec()
}

struct Anchor<'a> {
    point: &'a [f64],
    shift: Vec<f64>,
    radius: f64,
}

fn find_anchors<'a>(query: &[&'a [f64]], reference: &[&[f64]], k: usize) -> Vec<Anchor<'a>> {
    let reverse: Vec<_> = reference
        .iter()
        .map(|point| {
            let mut neighbors: Vec<_> = nearest(point, query, k, None)
                .into_iter()
                .map(|neighbor| neighbor.index)
                .collect();
            neighbors.sort_unstable();
            neighbors
        })
        .collect();
    let mut matches = Vec::new();
    for (row, &point) in query.iter().enumerate() {
        if let Some(best) = nearest(point, reference, k, None)
            .into_iter()
            .find(|other| reverse[other.index].binary_search(&row).is_ok())
        {
            matches.push((point, reference[best.index], best.distance));
        }
    }

    // Discard an isolated long match relative to the batch's typical match length.
    let mut lengths: Vec<_> = matches.iter().map(|entry| entry.2).collect();
    let Some(median) = quantile(&mut lengths, 0.5) else {
        return Vec::new();
    };
    let mut deviations: Vec<_> = lengths
        .iter()
        .map(|length| (length - median).abs())
        .collect();
    let mad = quantile(&mut deviations, 0.5).unwrap_or(0.0);
    let max_distance = (3.0 * median).max(median + 4.5 * mad);
    matches.retain(|entry| entry.2 <= max_distance);

    // Estimate local support from query-space anchor spacing. Duplicates contribute
    // displacements but cannot collapse the support radius of other anchors.
    let spacing: Vec<_> = matches
        .iter()
        .map(|(point, _, _)| {
            matches
                .iter()
                .map(|(other, _, _)| distance(point, other))
                .filter(|&length| length > 0.0)
                .min_by(f64::total_cmp)
        })
        .collect();
    let mut nonzero: Vec<_> = spacing.iter().flatten().copied().collect();
    let typical = quantile(&mut nonzero, 0.5).unwrap_or(0.0);
    matches
        .into_iter()
        .zip(spacing)
        .map(|((point, target, _), spacing)| Anchor {
            point,
            shift: point
                .iter()
                .zip(target)
                .map(|(from, to)| to - from)
                .collect(),
            radius: 3.0 * spacing.unwrap_or(typical).min(3.0 * typical),
        })
        .collect()
}

fn quantile(values: &mut [f64], fraction: f64) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable_by(f64::total_cmp);
    let h = (values.len() - 1) as f64 * fraction;
    let lower = h.floor() as usize;
    let upper = h.ceil() as usize;
    Some(values[lower] + (h - lower as f64) * (values[upper] - values[lower]))
}

fn correct(point: &[f64], anchors: &[Anchor<'_>], k: usize) -> Option<Vec<f64>> {
    let mut local: Vec<_> = anchors
        .iter()
        .enumerate()
        .filter_map(|(index, anchor)| {
            let distance = distance(point, anchor.point);
            (distance <= anchor.radius).then_some(Neighbor { index, distance })
        })
        .collect();
    local.sort_unstable();
    local.truncate(k);
    if local.is_empty() {
        return None;
    }
    let weighted: Vec<_> = local
        .iter()
        .map(|neighbor| {
            let anchor = &anchors[neighbor.index];
            let weight = if neighbor.distance == 0.0 {
                1.0
            } else {
                (-4.5 * (neighbor.distance / anchor.radius).powi(2)).exp()
            };
            (weight, &anchor.shift)
        })
        .collect();
    let half = weighted.iter().map(|entry| entry.0).sum::<f64>() / 2.0;
    let mut shifts = Vec::with_capacity(weighted.len());
    Some(
        point
            .iter()
            .enumerate()
            .map(|(axis, coordinate)| {
                shifts.clear();
                shifts.extend(
                    weighted
                        .iter()
                        .map(|&(weight, shift)| (shift[axis], weight)),
                );
                shifts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                let mut weight_sum = 0.0;
                let middle = shifts
                    .iter()
                    .find(|entry| {
                        weight_sum += entry.1;
                        weight_sum >= half
                    })
                    .expect("nonempty positive anchor weights have a weighted median");
                coordinate + middle.0
            })
            .collect(),
    )
}

const CONFIDENCE_BINS: usize = 10;

#[derive(Clone, Copy, Default)]
struct CalibrationBin {
    correct: usize,
    observed: usize,
}

struct Class<'a> {
    name: &'a str,
    rows: Vec<usize>,
    support_radius: Option<f64>,
    bins: [CalibrationBin; CONFIDENCE_BINS],
}

struct Transfer<'a> {
    points: Vec<&'a [f64]>,
    annotation: Vec<usize>,
    classes: Vec<Class<'a>>,
    k: usize,
}

#[derive(Clone, Copy)]
struct Call<'a> {
    label: &'a str,
    confidence: f64,
    status: &'static str,
}

impl Call<'_> {
    fn rejected(status: &'static str, confidence: f64) -> Self {
        Self {
            label: "",
            confidence,
            status,
        }
    }
}

impl<'a> Transfer<'a> {
    fn calibrate(
        input: &'a Coordinates,
        reference: &[usize],
        labels: &'a Labels,
        k: usize,
    ) -> Result<Self> {
        let mut names = BTreeMap::new();
        let mut points = Vec::new();
        let mut names_by_row = Vec::new();
        for &row in reference {
            if let Some(label) = labels
                .get(&input.cells[row])
                .filter(|label| !label.is_empty())
            {
                names.insert(label.as_str(), 0);
                points.push(input.points[row].as_slice());
                names_by_row.push(label.as_str());
            }
        }
        if points.is_empty() {
            return Err(Error::invalid("reference batch has no labeled cells"));
        }
        let mut classes = Vec::new();
        for (index, (&name, class)) in names.iter_mut().enumerate() {
            *class = index;
            classes.push(Class {
                name,
                rows: Vec::new(),
                support_radius: None,
                bins: [CalibrationBin::default(); CONFIDENCE_BINS],
            });
        }
        let annotation: Vec<_> = names_by_row.iter().map(|name| names[name]).collect();
        for (row, &class) in annotation.iter().enumerate() {
            classes[class].rows.push(row);
        }
        let mut transfer = Self {
            points,
            annotation,
            classes,
            k,
        };

        for (row, &point) in transfer.points.iter().enumerate() {
            if let Some((prediction, vote)) = transfer.vote(point, Some(row)) {
                let bin = &mut transfer.classes[prediction].bins[confidence_bin(vote)];
                bin.observed += 1;
                bin.correct += usize::from(prediction == transfer.annotation[row]);
            }
        }
        for class in &mut transfer.classes {
            let mut nearest_peers: Vec<_> = class
                .rows
                .iter()
                .filter_map(|&row| {
                    class
                        .rows
                        .iter()
                        .copied()
                        .filter(|&other| row != other)
                        .map(|other| distance(transfer.points[row], transfer.points[other]))
                        .min_by(f64::total_cmp)
                })
                .collect();
            class.support_radius = quantile(&mut nearest_peers, 0.95).map(|radius| 2.0 * radius);
        }
        Ok(transfer)
    }

    fn vote(&self, point: &[f64], skip: Option<usize>) -> Option<(usize, f64)> {
        let mut neighbors = nearest(point, &self.points, self.k, skip);
        // Stop at the first clear break in local scale. Apply the same rule
        // to held-out reference votes and queries, without consulting labels.
        if let Some(edge) = neighbors
            .windows(2)
            .position(|pair| pair[1].distance > std::f64::consts::SQRT_2 * pair[0].distance)
        {
            neighbors.truncate(edge + 1);
        }
        let closest = neighbors.first()?.distance;
        let mut votes = BTreeMap::new();
        let mut total = 0.0;
        for neighbor in neighbors {
            if closest == 0.0 && neighbor.distance > 0.0 {
                break;
            }
            let weight = if closest == 0.0 {
                1.0
            } else {
                closest / neighbor.distance
            };
            *votes.entry(self.annotation[neighbor.index]).or_insert(0.0) += weight;
            total += weight;
        }
        let mut ranked: Vec<(usize, f64)> = votes.into_iter().collect();
        ranked.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));
        let (class, votes) = ranked[0];
        if ranked
            .get(1)
            .is_some_and(|entry| (votes - entry.1) <= f64::EPSILON * total)
        {
            return None;
        }
        Some((class, (votes / total).min(1.0)))
    }

    fn predict(&self, point: &[f64], min_confidence: f64) -> Call<'a> {
        let Some((prediction, vote)) = self.vote(point, None) else {
            return Call::rejected("ambiguous_vote", 0.0);
        };
        let class = &self.classes[prediction];
        let Some(radius) = class.support_radius else {
            return Call::rejected("uncalibrated_label", 0.0);
        };
        if !class
            .rows
            .iter()
            .any(|&row| distance(point, self.points[row]) <= radius)
        {
            return Call::rejected("outside_reference_support", 0.0);
        }
        let (correct, observed) = class.bins[confidence_bin(vote)..]
            .iter()
            .fold((0, 0), |(correct, observed), bin| {
                (correct + bin.correct, observed + bin.observed)
            });
        if observed == 0 {
            return Call::rejected("uncalibrated_label", 0.0);
        }
        let confidence = vote.min((correct as f64 + 1.0) / (observed as f64 + 2.0));
        if confidence < min_confidence {
            return Call::rejected("low_confidence", confidence);
        }
        Call {
            label: class.name,
            confidence,
            status: "transferred",
        }
    }
}

fn confidence_bin(vote: f64) -> usize {
    ((vote * CONFIDENCE_BINS as f64) as usize).min(CONFIDENCE_BINS - 1)
}

fn write_table(
    path: &Path,
    write: impl FnOnce(&mut csv::Writer<File>) -> csv::Result<()>,
) -> Result<()> {
    write_atomic(path, |temporary| {
        let file = File::create(temporary).map_err(|error| Error::io(path, error))?;
        let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
        write(&mut writer).map_err(|error| table_error(path, error))?;
        writer.flush().map_err(|error| Error::io(path, error))
    })
}

fn write_outputs(
    args: &Args,
    coordinates: &Coordinates,
    corrected: &[Vec<f64>],
    calls: &[Call<'_>],
) -> Result<()> {
    let [embeddings, geometry, labels] = prepare_output_files(
        &args.out_dir,
        ["embeddings.tsv", "geometry.tsv", "labels.tsv"],
        &[&args.input, &args.metadata],
    )?;
    write_table(&embeddings, |writer| {
        writer.write_record(
            ["batch_id", "cell_id"]
                .into_iter()
                .chain(coordinates.names.iter().map(String::as_str)),
        )?;
        for ((batch, cell), point) in coordinates.cells.iter().zip(corrected) {
            writer.write_record(
                [batch.clone(), cell.clone()]
                    .into_iter()
                    .chain(point.iter().map(f64::to_string)),
            )?;
        }
        Ok(())
    })?;
    write_table(&geometry, |writer| {
        writer.write_record(
            std::iter::once("id").chain(coordinates.names.iter().map(String::as_str)),
        )?;
        for ((batch, cell), point) in coordinates.cells.iter().zip(corrected) {
            let id = format!("{}:{batch}{cell}", batch.len());
            writer.write_record(std::iter::once(id).chain(point.iter().map(f64::to_string)))?;
        }
        Ok(())
    })?;
    write_table(&labels, |writer| {
        writer.write_record(["batch_id", "cell_id", "label", "confidence", "status"])?;
        for ((batch, cell), call) in coordinates.cells.iter().zip(calls) {
            writer.serialize((batch, cell, call.label, call.confidence, call.status))?;
        }
        Ok(())
    })
}
