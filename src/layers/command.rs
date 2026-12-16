use super::*;
use std::path::PathBuf;

#[derive(clap::Args, Debug)]
pub struct Args {
    #[command(subcommand)]
    action: Action,
}
#[derive(clap::Subcommand, Debug)]
enum Action {
    /// Build a self-contained experiment from named matrix sources.
    Create {
        #[arg(long)]
        manifest: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// Split columns using a barcode and group table.
    Split {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        assay: String,
        #[arg(long, value_delimiter = ',', required = true)]
        layers: Vec<String>,
        #[arg(long)]
        groups: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// Join disjoint layers in the assay's cell and feature order.
    Join {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        assay: String,
        #[arg(long, value_delimiter = ',', required = true)]
        layers: Vec<String>,
        #[arg(long)]
        name: String,
        #[arg(long)]
        out: PathBuf,
    },
    /// List assays, layers, dimensions and expression scales.
    Inspect {
        #[arg(long)]
        input: PathBuf,
    },
    /// Export a named layer to Matrix Market with both axes.
    Export {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        assay: String,
        #[arg(long)]
        layer: String,
        #[arg(long)]
        out: PathBuf,
    },
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Source {
    assay: String,
    layer: String,
    input: PathBuf,
    feature_type: Option<String>,
    source_layer: Option<String>,
    #[serde(default)]
    coerce_integral_counts: bool,
    scale: Option<ExpressionScale>,
    #[serde(default)]
    signed_tsv: bool,
}
fn invalid(e: impl std::fmt::Display) -> Error {
    Error::invalid(e.to_string())
}

fn signed(path: &Path) -> Result<Layer> {
    let mut t = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .map_err(invalid)?;
    let cells: Vec<_> = t
        .headers()
        .map_err(invalid)?
        .iter()
        .skip(1)
        .map(String::from)
        .collect();
    let mut columns = vec![vec![]; cells.len()];
    let mut features = vec![];
    for record in t.records() {
        let record = record.map_err(invalid)?;
        let row = u32::try_from(features.len()).map_err(invalid)?;
        features.push(Feature {
            id: record[0].into(),
            symbol: record[0].into(),
            kind: "Gene Expression".into(),
        });
        for (i, s) in record.iter().skip(1).enumerate() {
            let x = s.parse::<f32>().map_err(invalid)?;
            if x != 0. {
                columns[i].push((row, x));
            }
        }
    }
    let (mut offsets, mut rows, mut values) = (vec![0], vec![], vec![]);
    for col in columns {
        for (i, x) in col {
            rows.push(i);
            values.push(x);
        }
        offsets.push(values.len() as u64);
    }
    Ok(Layer {
        cells,
        features,
        scale: ExpressionScale::OtherTransformed,
        offsets,
        rows,
        values: Values::Float(values),
    })
}

fn create(manifest: &Path, out: &Path) -> Result<()> {
    let sources: Vec<Source> =
        serde_json::from_reader(File::open(manifest).map_err(|e| Error::io(manifest, e))?)
            .map_err(invalid)?;
    let mut exp = Experiment::default();
    for src in sources {
        let path = manifest.parent().unwrap_or(Path::new(".")).join(src.input);
        if src.signed_tsv {
            if src.scale.is_some()
                || src.feature_type.is_some()
                || src.source_layer.is_some()
                || src.coerce_integral_counts
            {
                return Err(Error::invalid("signed TSV cannot use matrix overrides"));
            }
            let mut matrix = signed(&path)?;
            if let Ok(assay) = exp.assay(&src.assay) {
                let map: HashMap<_, _> = assay.features.iter().map(|g| (&g.id, g)).collect();
                for g in &mut matrix.features {
                    if let Some(prev) = map.get(&g.id) {
                        *g = (*prev).clone();
                    }
                }
            }
            exp.add(&src.assay, &src.layer, matrix)?;
        } else {
            let mut data = crate::input::load_with_options(
                &path,
                crate::input::InputOptions {
                    layer: src.source_layer.as_deref(),
                    coerce_integral_counts: src.coerce_integral_counts,
                    expression_scale: src.scale,
                    ..Default::default()
                },
            )?
            .dataset;
            if let Some(kind) = src.feature_type {
                data = data.select_feature_type(&kind)?;
            }
            exp.insert(&src.assay, &src.layer, &data)?;
        }
    }
    exp.save(out)
}
fn groups(path: &Path) -> Result<HashMap<String, String>> {
    let mut t = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .map_err(invalid)?;
    if !t
        .headers()
        .map_err(invalid)?
        .iter()
        .eq(["barcode", "group"])
    {
        return Err(Error::invalid("expected barcode and group columns"));
    }
    let mut groups = HashMap::new();
    for r in t.records() {
        let r = r.map_err(invalid)?;
        if !valid(&r[0]) || !key(&r[1]) || groups.insert(r[0].to_owned(), r[1].to_owned()).is_some()
        {
            return Err(Error::invalid("invalid or duplicate grouping key"));
        }
    }
    Ok(groups)
}
fn export(layer: &Layer, dir: &Path) -> Result<()> {
    let write = |name: &str, write: &dyn Fn(&mut BufWriter<File>) -> std::io::Result<()>| {
        let path = dir.join(name);
        let mut f = BufWriter::new(File::create(&path).map_err(|e| Error::io(&path, e))?);
        write(&mut f)
            .and_then(|_| f.flush())
            .map_err(|e| Error::io(&path, e))
    };
    std::fs::create_dir(dir).map_err(|e| Error::io(dir, e))?;
    let cleanup = std::mem::DropGuard::new(dir, |p| {
        let _ = std::fs::remove_dir_all(p);
    });
    write("features.tsv", &|f| {
        layer
            .features
            .iter()
            .try_for_each(|g| writeln!(f, "{}\t{}\t{}", g.id, g.symbol, g.kind))
    })?;
    write("barcodes.tsv", &|f| {
        layer.cells.iter().try_for_each(|c| writeln!(f, "{c}"))
    })?;
    write("matrix.mtx", &|f| {
        let encoding = match layer.values {
            Values::Float(_) => "real",
            Values::Integer(_) => "integer",
        };
        writeln!(f, "%%MatrixMarket matrix coordinate {encoding} general")?;
        writeln!(
            f,
            "{} {} {}",
            layer.features.len(),
            layer.cells.len(),
            layer.rows.len()
        )?;
        for (col, p) in layer.offsets.windows(2).enumerate() {
            for i in p[0] as usize..p[1] as usize {
                write!(f, "{} {} ", layer.rows[i] + 1, col + 1)?;
                match &layer.values {
                    Values::Integer(v) => writeln!(f, "{}", v[i])?,
                    Values::Float(v) => writeln!(f, "{}", v[i])?,
                }
            }
        }
        Ok(())
    })?;
    write("expression.json", &|f| {
        Ok(serde_json::to_writer(f, &layer.scale)?)
    })?;
    std::mem::forget(cleanup);
    Ok(())
}
pub fn run(args: Args) -> Result<()> {
    let out = match &args.action {
        Action::Create { out, .. } | Action::Split { out, .. } | Action::Join { out, .. } => {
            Some(out)
        }
        _ => None,
    };
    if let Some(path) = out
        && (path.try_exists().map_err(|e| Error::io(path, e))?
            || path.extension().is_none_or(|ext| ext != "scg"))
    {
        return Err(Error::invalid("output must be a new .scg file"));
    }
    match args.action {
        Action::Create { manifest, out } => create(&manifest, &out),
        Action::Split {
            input,
            assay,
            layers,
            groups: path,
            out,
        } => {
            let mut exp = Experiment::open(&input)?;
            let groups = groups(&path)?;
            for l in layers {
                exp.split(&assay, &l, &groups)?;
            }
            exp.save(&out)
        }
        Action::Join {
            input,
            assay,
            layers,
            name,
            out,
        } => {
            let mut exp = Experiment::open(&input)?;
            exp.join(&assay, &layers, &name)?;
            exp.save(&out)
        }
        Action::Export {
            input,
            assay,
            layer,
            out,
        } => export(Experiment::open(&input)?.get(&assay, &layer)?, &out),
        Action::Inspect { input } => {
            let exp = Experiment::open(&input)?;
            let mut summary = vec![];
            for (a, assay) in &exp.assays {
                for (l, v) in &assay.layers {
                    summary.push(serde_json::json!({"assay":a,"layer":l,"cells":v.cells.len(),"features":v.features.len(),"nnz":v.rows.len(),"scale":v.scale}));
                }
            }
            println!(
                "{}",
                serde_json::json!({"cells":exp.cells.len(),"layers":summary})
            );
            Ok(())
        }
    }
}
