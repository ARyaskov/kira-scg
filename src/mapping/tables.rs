use std::{
    collections::{BTreeMap, HashMap, HashSet},
    path::Path,
};

use crate::{Error, Result, output};

use super::{Args, Reference, alignment::Mapped};

fn read(path: &Path, cells: &[String]) -> Result<(Vec<String>, Vec<csv::StringRecord>)> {
    let table_error = |e: csv::Error| Error::tsv(path, e.to_string());
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .map_err(table_error)?;
    let headers = table.headers().map_err(table_error)?.clone();
    if headers.iter().any(str::is_empty)
        || headers.iter().collect::<HashSet<_>>().len() != headers.len()
    {
        return Err(Error::tsv(path, "column names must be nonempty and unique"));
    }
    let key = headers
        .iter()
        .position(|h| matches!(h, "id" | "barcode"))
        .ok_or_else(|| Error::tsv(path, "expected id or barcode column"))?;
    let lookup: HashMap<_, _> = cells
        .iter()
        .enumerate()
        .map(|(i, id)| (id.as_str(), i))
        .collect();
    let mut records = vec![None; cells.len()];
    for row in table.records() {
        let row = row.map_err(table_error)?;
        let id = &row[key];
        let index = lookup
            .get(id)
            .ok_or_else(|| Error::tsv(path, format!("unknown reference cell {id}")))?;
        let previous = records[*index].replace(
            row.iter()
                .enumerate()
                .filter(|(i, _)| *i != key)
                .map(|(_, v)| v)
                .collect(),
        );
        if previous.is_some() {
            return Err(Error::tsv(path, format!("duplicate reference cell {id}")));
        }
    }
    let records = records
        .into_iter()
        .zip(cells)
        .map(|(row, cell)| {
            row.ok_or_else(|| Error::tsv(path, format!("missing reference cell {cell}")))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((
        headers
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != key)
            .map(|(_, h)| h.to_string())
            .collect(),
        records,
    ))
}

pub(super) fn metadata(path: &Path, cells: &[String]) -> Result<BTreeMap<String, Vec<String>>> {
    let (headers, rows) = read(path, cells)?;
    Ok(headers
        .into_iter()
        .enumerate()
        .map(|(i, name)| (name, rows.iter().map(|row| row[i].to_string()).collect()))
        .collect())
}

pub(super) fn coordinates(path: &Path, cells: &[String]) -> Result<Vec<[f64; 2]>> {
    let (headers, rows) = read(path, cells)?;
    if headers.len() != 2 {
        return Err(Error::tsv(
            path,
            "reference UMAP requires exactly two coordinate columns",
        ));
    }
    rows.iter()
        .map(|row| {
            let number = |i: usize| {
                row[i]
                    .parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| Error::tsv(path, "coordinates must be finite"))
            };
            Ok([number(0)?, number(1)?])
        })
        .collect()
}

pub(super) struct Predictions {
    headers: Vec<String>,
    rows: Vec<Vec<String>>,
}

pub(super) fn predict(reference: &Reference, mapped: &Mapped, args: &Args) -> Result<Predictions> {
    let mut headers = vec!["id".to_string()];
    for name in &args.categorical {
        headers.extend([name.clone(), format!("{name}_score")]);
    }
    headers.extend(args.continuous.iter().cloned());
    if headers.iter().collect::<HashSet<_>>().len() != headers.len() {
        return Err(Error::invalid("duplicate transfer output column names"));
    }
    let column = |name: &String| {
        reference
            .metadata
            .get(name)
            .ok_or_else(|| Error::invalid(format!("missing reference metadata column {name}")))
    };
    let categorical = args
        .categorical
        .iter()
        .map(column)
        .collect::<Result<Vec<_>>>()?;
    let continuous = args
        .continuous
        .iter()
        .map(|name| {
            column(name)?
                .iter()
                .map(|v| {
                    if v.is_empty() {
                        return Ok(None);
                    }
                    v.parse::<f64>()
                        .ok()
                        .filter(|v| v.is_finite())
                        .map(Some)
                        .ok_or_else(|| {
                            Error::invalid(format!(
                                "nonfinite or nonnumeric reference value in {name}"
                            ))
                        })
                })
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let mut rows = Vec::with_capacity(mapped.query.len());
    for weights in &mapped.weights {
        let mut row = Vec::with_capacity(headers.len() - 1);
        for values in &categorical {
            let mut votes = BTreeMap::new();
            for &(r, weight) in weights {
                if !values[r].is_empty() {
                    *votes.entry(values[r].as_str()).or_insert(0.0_f64) += weight;
                }
            }
            let mut ranking: Vec<_> = votes.into_iter().collect();
            ranking.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(b.0)));
            let (label, score) = ranking.first().map_or(("", 0.0), |&(winner, score)| {
                let tied = ranking
                    .get(1)
                    .is_some_and(|runner_up| (runner_up.1 - score).abs() <= 1e-12);
                (if tied { "" } else { winner }, score.clamp(0.0, 1.0))
            });
            row.extend([label.to_string(), score.to_string()]);
        }
        for values in &continuous {
            // Weight incrementally to avoid summing large same-sign values.
            let mut mean = 0.0;
            let mut mass = 0.0;
            for &(r, weight) in weights {
                if let Some(value) = values[r] {
                    mass += weight;
                    let share = weight / mass;
                    mean = (1.0 - share) * mean + share * value;
                }
            }
            row.push(if mass > 0.0 {
                mean.to_string()
            } else {
                String::new()
            });
        }
        rows.push(row);
    }
    Ok(Predictions { headers, rows })
}

fn write(path: &Path, header: &[String], rows: impl Iterator<Item = Vec<String>>) -> Result<()> {
    output::write_atomic(path, |tmp| {
        let error = |e: csv::Error| Error::tsv(path, e.to_string());
        let mut file = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(tmp)
            .map_err(error)?;
        file.write_record(header).map_err(error)?;
        for row in rows {
            file.write_record(row).map_err(error)?;
        }
        file.flush().map_err(|e| Error::io(path, e))
    })
}

pub(super) fn outputs(
    reference: &Reference,
    query: &[String],
    mapped: &Mapped,
    predictions: &Predictions,
    projected: Option<&[[f64; 2]]>,
    args: &Args,
) -> Result<()> {
    let inputs = [
        Some(args.query.as_path()),
        args.reference.as_deref(),
        args.reference_model.as_deref(),
        args.reference_metadata.as_deref(),
        args.reference_umap.as_deref(),
    ];
    let inputs: Vec<_> = inputs.into_iter().flatten().collect();
    let mut outputs: Vec<_> = [
        "anchors.tsv",
        "embeddings.tsv",
        "predictions.tsv",
        "features.tsv",
    ]
    .iter()
    .map(|name| args.out_dir.join(name))
    .collect();
    if projected.is_some() {
        outputs.push(args.out_dir.join("umap.tsv"));
        outputs.push(args.out_dir.join("reference-umap.tsv"));
    }
    if let Some(path) = &args.save_reference {
        outputs.push(path.clone());
    }
    output::prepare_output_paths(&args.out_dir, &outputs, &inputs)?;
    write(
        &outputs[0],
        &["reference_id".into(), "query_id".into(), "distance".into()],
        mapped.anchors.iter().map(|a| {
            vec![
                reference.cells[a.reference].clone(),
                query[a.query].clone(),
                a.distance.to_string(),
            ]
        }),
    )?;
    let mut columns = vec!["batch_id".into(), "cell_id".into()];
    columns.extend((1..=mapped.reference[0].len()).map(|i| format!("PC{i}")));
    let point = |batch: &str, cell: &String, coords: &Vec<f64>| {
        let mut row = vec![batch.to_string(), cell.clone()];
        row.extend(coords.iter().map(f64::to_string));
        row
    };
    write(
        &outputs[1],
        &columns,
        reference
            .cells
            .iter()
            .zip(&mapped.reference)
            .map(|(c, x)| point("reference", c, x))
            .chain(
                query
                    .iter()
                    .zip(&mapped.query)
                    .map(|(c, x)| point("query", c, x)),
            ),
    )?;
    write(
        &outputs[2],
        &predictions.headers,
        query.iter().zip(&predictions.rows).map(|(id, values)| {
            std::iter::once(id.clone())
                .chain(values.iter().cloned())
                .collect()
        }),
    )?;
    write(
        &outputs[3],
        &["feature_id".into()],
        reference.genes.iter().map(|id| vec![id.clone()]),
    )?;
    if let (Some(projected), Some(ref_umap)) = (projected, &reference.umap) {
        let header = ["id".into(), "UMAP1".into(), "UMAP2".into()];
        let row = |(id, pos): (&String, &[f64; 2])| {
            vec![id.clone(), pos[0].to_string(), pos[1].to_string()]
        };
        write(&outputs[4], &header, query.iter().zip(projected).map(row))?;
        write(
            &outputs[5],
            &header,
            reference.cells.iter().zip(ref_umap).map(row),
        )?;
    }
    Ok(())
}
