use std::{
    collections::HashSet,
    fs::File,
    io::{BufReader, Read},
    path::Path,
};

use kira_scg::{
    Error, Result,
    clustering::{self, ClusteringConfig},
    embedding::{EmbeddingResult, Initialization, tsne, umap},
    geometry_cli::{
        ClusterArgs, EmbedArgs, Geometry, GraphArgs, GraphKind, InitKind, NeighborsArgs,
        SearchArgs, StagePaths, Symmetry, TsneArgs, TsneBackend, TsneSource, UmapArgs, UmapSource,
    },
    graph::{self, KnnWeight, Symmetrization, WeightedGraph},
    neighbors::{KnnGraph, Metric, NeighborConfig, NeighborIndex, NeighborMethod},
    output::{check_distinct_outputs, prepare_output_paths, write_atomic, write_json},
    pipeline::with_threads,
};
use serde::{Deserialize, Serialize, de::DeserializeOwned};

const VERSION: u32 = 1;

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Ranked<I, N, D> {
    format: String,
    version: u32,
    ids: I,
    k: usize,
    indices: N,
    distances: D,
    metric: Metric,
    method: NeighborMethod,
}

#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
enum GraphMeaning {
    KnnUnit,
    KnnDistance,
    Snn,
    UmapFuzzy,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Csr<I, O, N, W> {
    format: String,
    version: u32,
    kind: GraphMeaning,
    ids: I,
    offsets: O,
    indices: N,
    weights: W,
    pruned_edges: u64,
}

pub fn run(args: Geometry) -> Result<()> {
    match args {
        Geometry::Neighbors(args) => search_stage(args),
        Geometry::Graph(args) => graph_stage(args),
        Geometry::Cluster(args) => cluster_stage(args),
        Geometry::Umap(args) => umap_stage(args),
        Geometry::Tsne(args) => tsne_stage(args),
    }
}

fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn prepare(paths: &StagePaths, inputs: &[&Path], extra: Option<&Path>) -> Result<usize> {
    let budget = paths
        .memory_mib
        .checked_mul(1024 * 1024)
        .filter(|&v| v != 0 && v <= isize::MAX as usize)
        .ok_or_else(|| Error::invalid("--memory-mib must be a positive, addressable budget"))?;
    let mut checked_inputs = vec![paths.input.as_path()];
    checked_inputs.extend(inputs);
    prepare_output_paths(
        parent(&paths.out),
        std::slice::from_ref(&paths.out),
        &checked_inputs,
    )?;
    if let Some(extra) = extra {
        prepare_output_paths(parent(extra), &[extra.to_path_buf()], &checked_inputs)?;
        check_distinct_outputs(&paths.out, extra)?;
    }
    Ok(budget)
}

fn search_config(args: &SearchArgs, seed: u64, budget: usize) -> NeighborConfig {
    NeighborConfig {
        method: args.neighbor_method,
        auto_threshold: args.auto_threshold,
        construction_effort: args.construction_effort,
        search_effort: args.search_effort,
        seed,
        memory_budget_bytes: budget,
        ..NeighborConfig::default()
    }
}

fn search_stage(args: NeighborsArgs) -> Result<()> {
    let inputs: Vec<_> = args.index_in.as_deref().into_iter().collect();
    let budget = prepare(&args.paths, &inputs, args.index_out.as_deref())?;
    let points = read_coordinates(&args.paths.input, args.search.dims.as_deref(), budget)?;
    let cfg = NeighborConfig {
        metric: args.metric,
        k: args.neighbors,
        include_self: args.include_self,
        l2_normalize: args.l2_normalize,
        ..search_config(&args.search, args.seed, budget)
    };
    let graph = with_threads(args.search.threads, || {
        let index = if let Some(path) = &args.index_in {
            NeighborIndex::load(path, &points.data, points.ids.len(), points.dims, &cfg)?
        } else {
            NeighborIndex::build(&points.data, points.ids.len(), points.dims, &cfg)?
        };
        let graph = index.query_all()?;
        if let Some(path) = &args.index_out {
            index.save(path)?;
        }
        Ok(graph)
    })?;
    write_json(
        &args.paths.out,
        &Ranked {
            format: "kira-scg-ranked-neighbors".into(),
            version: VERSION,
            ids: &points.ids,
            k: graph.k(),
            indices: graph.indices(),
            distances: graph.distances(),
            metric: graph.metric(),
            method: graph.method(),
        },
    )
}

fn graph_stage(args: GraphArgs) -> Result<()> {
    let budget = prepare(&args.paths, &[], None)?;
    let (ids, neighbors) = ranked_input(&args.paths.input, budget)?;
    let (meaning, graph, pruned_edges) = match args.kind {
        GraphKind::Snn => {
            if args.distance_weights {
                return Err(Error::invalid("SNN weights are Jaccard coefficients"));
            }
            let (g, pruned) =
                graph::snn_with_diagnostics(&neighbors, args.prune, args.include_self, budget)?;
            (GraphMeaning::Snn, g, pruned)
        }
        GraphKind::Knn => {
            let symmetry = match args.symmetry {
                Symmetry::Directed => Symmetrization::Directed,
                Symmetry::Union => Symmetrization::Union,
                Symmetry::Mutual => Symmetrization::Mutual,
            };
            let (meaning, weights) = if args.distance_weights {
                (GraphMeaning::KnnDistance, KnnWeight::Distance)
            } else {
                (GraphMeaning::KnnUnit, KnnWeight::Unit)
            };
            (
                meaning,
                graph::knn_graph(&neighbors, symmetry, weights, args.include_self, budget)?,
                0,
            )
        }
        GraphKind::Fuzzy => {
            if args.include_self || args.distance_weights {
                return Err(Error::invalid(
                    "UMAP fuzzy graphs use membership strengths and omit self-loops",
                ));
            }
            let cfg = umap::UmapConfig {
                n_neighbors: args.neighbors,
                local_connectivity: args.local_connectivity,
                set_op_mix_ratio: args.set_op_mix_ratio,
                memory_budget_bytes: budget,
                ..umap::UmapConfig::default()
            };
            (
                GraphMeaning::UmapFuzzy,
                umap::fuzzy_graph(&neighbors, &cfg)?.graph,
                0,
            )
        }
    };
    write_json(
        &args.paths.out,
        &Csr {
            format: "kira-scg-csr".into(),
            version: VERSION,
            kind: meaning,
            ids,
            offsets: graph.offsets(),
            indices: graph.indices(),
            weights: graph.weights(),
            pruned_edges,
        },
    )
}

fn cluster_stage(args: ClusterArgs) -> Result<()> {
    let inputs: Vec<_> = args.initial.as_deref().into_iter().collect();
    let budget = prepare(&args.paths, &inputs, args.diagnostics.as_deref())?;
    let (ids, graph, meaning) = csr_input(&args.paths.input, budget)?;
    if meaning == GraphMeaning::KnnDistance {
        return Err(Error::invalid(
            "distance-weighted KNN does not represent clustering similarity",
        ));
    }
    let initial = args
        .initial
        .as_deref()
        .map(|p| initial_labels(p, &ids))
        .transpose()?;
    let mut resolutions = HashSet::new();
    let mut result = Vec::new();
    let base = ClusteringConfig {
        method: args.method,
        objective: args.objective,
        random_starts: args.random_starts,
        seed: args.seed,
        ..ClusteringConfig::default()
    };
    let bytes = ids
        .len()
        .checked_mul(args.resolution.len())
        .and_then(|n| n.checked_mul(8));
    if bytes.is_none_or(|n| n > budget) {
        return Err(Error::invalid(
            "clustering memberships exceed the memory budget",
        ));
    }
    for resolution in args.resolution {
        let bits = if resolution == 0.0 {
            0
        } else {
            resolution.to_bits()
        };
        if !resolutions.insert(bits) {
            return Err(Error::invalid("duplicate clustering resolution"));
        }
        let config = ClusteringConfig { resolution, ..base };
        result.push(clustering::cluster(&graph, &config, initial.as_deref())?);
    }
    tsv_output(&args.paths.out, |w| {
        let header = std::iter::once("barcode".to_owned()).chain(result.iter().map(|r| {
            if result.len() == 1 {
                "cluster".to_owned()
            } else {
                format!("cluster_{}", r.resolution)
            }
        }));
        w.write_record(header)?;
        for (row, id) in ids.iter().enumerate() {
            w.write_record(
                std::iter::once(id.clone())
                    .chain(result.iter().map(|r| r.memberships[row].to_string())),
            )?;
        }
        Ok(())
    })?;
    if let Some(path) = &args.diagnostics {
        write_json(path, &result)?;
    }
    Ok(())
}

fn umap_stage(args: UmapArgs) -> Result<()> {
    let inputs: Vec<_> = args
        .embedding
        .init_coordinates
        .as_deref()
        .into_iter()
        .collect();
    let budget = prepare(&args.paths, &inputs, None)?;
    let config = umap::UmapConfig {
        n_neighbors: args.neighbors,
        n_components: args.embedding.components,
        min_dist: args.min_dist,
        spread: args.spread,
        local_connectivity: args.local_connectivity,
        set_op_mix_ratio: args.set_op_mix_ratio,
        repulsion_strength: args.repulsion_strength,
        negative_sample_rate: args.negative_sample_rate,
        learning_rate: args.learning_rate,
        n_epochs: args.epochs,
        seed: args.embedding.seed,
        memory_budget_bytes: budget,
    };
    let initial = |ids: &[String]| load_initial(&args.embedding, ids, budget);
    let (ids, result) = match args.source {
        UmapSource::Points => {
            let points = read_coordinates(&args.paths.input, args.search.dims.as_deref(), budget)?;
            let initial = initial(&points.ids)?;
            let init = initialize(
                &args.embedding,
                initial.as_ref(),
                Some(&points),
                InitKind::Spectral,
            )?;
            let neighbors = NeighborConfig {
                metric: args.metric,
                ..search_config(&args.search, args.embedding.seed, budget)
            };
            let result = with_threads(args.search.threads, || {
                umap::fit_points(
                    &points.data,
                    points.ids.len(),
                    points.dims,
                    &neighbors,
                    &config,
                    init,
                )
            })?;
            (points.ids, result.embedding)
        }
        UmapSource::Neighbors => {
            validate_precomputed(&args.search)?;
            let (ids, neighbors) = ranked_input(&args.paths.input, budget)?;
            let initial = initial(&ids)?;
            let init = initialize(&args.embedding, initial.as_ref(), None, InitKind::Spectral)?;
            (ids, umap::fit(&neighbors, &config, init)?.embedding)
        }
        UmapSource::Fuzzy => {
            validate_precomputed(&args.search)?;
            let (ids, graph, meaning) = csr_input(&args.paths.input, budget)?;
            if meaning != GraphMeaning::UmapFuzzy {
                return Err(Error::invalid(
                    "UMAP graph input requires a fuzzy membership graph",
                ));
            }
            let initial = initial(&ids)?;
            let init = initialize(&args.embedding, initial.as_ref(), None, InitKind::Spectral)?;
            (ids, umap::fit_graph(&graph, &config, init)?)
        }
    };
    embedding_output(&args.paths.out, &ids, "UMAP", &result)
}

fn validate_precomputed(search: &SearchArgs) -> Result<()> {
    if search.dims.is_some()
        || search.neighbor_method != NeighborMethod::Exact
        || search.threads.is_some()
    {
        return Err(Error::invalid(
            "precomputed input already defines coordinate dimensions and neighbor search",
        ));
    }
    Ok(())
}

fn tsne_stage(args: TsneArgs) -> Result<()> {
    let inputs: Vec<_> = args
        .embedding
        .init_coordinates
        .as_deref()
        .into_iter()
        .collect();
    let budget = prepare(&args.paths, &inputs, None)?;
    let config = tsne::TsneConfig {
        method: match args.method {
            TsneBackend::Exact => tsne::TsneMethod::Exact,
            TsneBackend::BarnesHut => tsne::TsneMethod::BarnesHut,
        },
        n_components: args.embedding.components,
        perplexity: args.perplexity,
        early_exaggeration: args.early_exaggeration,
        exaggeration_iters: args.exaggeration_iters,
        learning_rate: args.learning_rate,
        initial_momentum: args.initial_momentum,
        final_momentum: args.final_momentum,
        iterations: args.iterations,
        theta: args.theta,
        seed: args.embedding.seed,
        memory_budget_bytes: budget,
    };
    if matches!(args.source, TsneSource::Neighbors) {
        validate_precomputed(&args.search)?;
        let (ids, neighbors) = ranked_input(&args.paths.input, budget)?;
        let initial = load_initial(&args.embedding, &ids, budget)?;
        let init = initialize(&args.embedding, initial.as_ref(), None, InitKind::Random)?;
        let result = tsne::fit_neighbors(&neighbors, &config, init)?;
        return embedding_output(&args.paths.out, &ids, "TSNE", &result);
    }
    let points = read_coordinates(&args.paths.input, args.search.dims.as_deref(), budget)?;
    let initial = load_initial(&args.embedding, &points.ids, budget)?;
    let init = initialize(
        &args.embedding,
        initial.as_ref(),
        Some(&points),
        InitKind::Pca,
    )?;
    let result = match args.method {
        TsneBackend::Exact => {
            if args.search.neighbor_method != NeighborMethod::Exact || args.search.threads.is_some()
            {
                return Err(Error::invalid(
                    "exact t-SNE evaluates all distances sequentially; use Barnes-Hut for configurable neighbor search",
                ));
            }
            tsne::fit(&points.data, points.dims, &config, init)?
        }
        TsneBackend::BarnesHut => {
            let neighbors = search_config(&args.search, args.embedding.seed, budget);
            with_threads(args.search.threads, || {
                tsne::fit_points_with_neighbors(
                    &points.data,
                    points.dims,
                    &neighbors,
                    &config,
                    init,
                )
            })?
        }
    };
    embedding_output(&args.paths.out, &points.ids, "TSNE", &result)
}

struct Coordinates {
    ids: Vec<String>,
    data: Vec<f32>,
    dims: usize,
}

fn load_initial(args: &EmbedArgs, ids: &[String], budget: usize) -> Result<Option<Coordinates>> {
    args.init_coordinates.as_deref().map(|path| {
        let coords = read_coordinates(path, None, budget)?;
        if coords.ids != ids || coords.dims != args.components {
            return Err(Error::invalid("initialization TSV must have the same ordered cell identifiers and output dimensions"));
        }
        Ok(coords)
    }).transpose()
}

fn initialize<'a>(
    args: &EmbedArgs,
    explicit: Option<&'a Coordinates>,
    points: Option<&'a Coordinates>,
    default: InitKind,
) -> Result<Initialization<'a>> {
    if let Some(coords) = explicit {
        return Ok(Initialization::Coordinates(&coords.data));
    }
    Ok(match args.init.unwrap_or(default) {
        InitKind::Spectral => Initialization::Spectral,
        InitKind::Random => Initialization::Random,
        InitKind::Pca => {
            let points = points
                .ok_or_else(|| Error::invalid("PCA initialization needs a coordinate input TSV"))?;
            Initialization::Pca {
                scores: &points.data,
                dimensions: points.dims,
            }
        }
    })
}

fn read_coordinates(path: &Path, selection: Option<&str>, budget: usize) -> Result<Coordinates> {
    let mut csv = tsv_input(path)?;
    let header = csv.headers().map_err(|e| table_error(path, e))?;
    let ncols = header.len().saturating_sub(1);
    if ncols == 0
        || !matches!(header.get(0), Some("id" | "barcode"))
        || header.iter().skip(1).any(str::is_empty)
        || header.iter().collect::<HashSet<_>>().len() != header.len()
    {
        return Err(Error::invalid(
            "coordinate TSV needs a unique header with id or barcode followed by numeric columns",
        ));
    }
    let selected = dimensions(selection, ncols)?;
    let mut data = Vec::new();
    let mut ids = Vec::new();
    let mut bytes = 0usize;
    for row in csv.records() {
        let row = row.map_err(|e| table_error(path, e))?;
        let id = &row[0];
        bytes = bytes
            .checked_add(selected.len() * size_of::<f32>() + 64 + id.len())
            .filter(|&v| v <= budget)
            .ok_or_else(|| Error::invalid("coordinate TSV exceeds the memory budget"))?;
        for &column in &selected {
            let value = row[column]
                .parse::<f32>()
                .ok()
                .filter(|x| x.is_finite())
                .ok_or_else(|| {
                    table_error(
                        path,
                        format!("cell {id:?} coordinate column {column} must be finite"),
                    )
                })?;
            data.push(value);
        }
        ids.push(id.to_owned());
    }
    validate_ids(&ids)?;
    Ok(Coordinates {
        ids,
        data,
        dims: selected.len(),
    })
}

fn dimensions(selection: Option<&str>, ncols: usize) -> Result<Vec<usize>> {
    let Some(selection) = selection else {
        return Ok((1..=ncols).collect());
    };
    let error = || {
        Error::invalid("select unique one-based coordinate indices within the input column count")
    };
    let parse = |text: &str| {
        text.parse::<usize>()
            .ok()
            .filter(|&n| (1..=ncols).contains(&n))
            .ok_or_else(error)
    };
    let mut result = Vec::new();
    let mut seen = HashSet::new();
    for field in selection.split(',') {
        let (lo, hi) = if let Some((lo, hi)) = field.split_once(':') {
            (parse(lo)?, parse(hi)?)
        } else {
            let index = parse(field)?;
            (index, index)
        };
        if lo > hi {
            return Err(error());
        }
        for col in lo..=hi {
            if !seen.insert(col) {
                return Err(error());
            }
            result.push(col);
        }
    }
    Ok(result)
}

fn validate_ids(ids: &[String]) -> Result<()> {
    let mut seen = HashSet::new();
    if ids.is_empty()
        || ids
            .iter()
            .any(|id| id.trim().is_empty() || !seen.insert(id))
    {
        return Err(Error::invalid(
            "geometry input needs unique, nonempty cell identifiers",
        ));
    }
    Ok(())
}

type RankedInput = Ranked<Vec<String>, Vec<u32>, Vec<f64>>;
type CsrInput = Csr<Vec<String>, Vec<u64>, Vec<u32>, Vec<f32>>;

fn ranked_input(path: &Path, budget: usize) -> Result<(Vec<String>, KnnGraph)> {
    let value: RankedInput = read_json(path, budget)?;
    if value.format != "kira-scg-ranked-neighbors" || value.version != VERSION {
        return Err(Error::invalid(
            "unsupported ranked neighbor format or version",
        ));
    }
    validate_ids(&value.ids)?;
    let graph = KnnGraph::new(
        value.ids.len(),
        value.k,
        value.indices,
        value.distances,
        value.metric,
    )?;
    Ok((value.ids, graph))
}

fn csr_input(path: &Path, budget: usize) -> Result<(Vec<String>, WeightedGraph, GraphMeaning)> {
    let value: CsrInput = read_json(path, budget)?;
    if value.format != "kira-scg-csr" || value.version != VERSION {
        return Err(Error::invalid("unsupported CSR graph format or version"));
    }
    validate_ids(&value.ids)?;
    let graph = WeightedGraph::new(value.offsets, value.indices, value.weights)?;
    if value.ids.len() != graph.n_nodes() {
        return Err(Error::invalid(
            "CSR graph shape does not match cell identifiers",
        ));
    }
    Ok((value.ids, graph, value.kind))
}

fn read_json<T: DeserializeOwned>(path: &Path, budget: usize) -> Result<T> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    let metadata = file.metadata().map_err(|e| Error::io(path, e))?;
    if !metadata.is_file() || metadata.len() > budget as u64 {
        return Err(Error::invalid(
            "geometry JSON must be a file within the input byte budget",
        ));
    }
    let reader = BufReader::new(file.take(budget as u64));
    serde_json::from_reader(reader).map_err(|e| table_error(path, e))
}

fn tsv_input(path: &Path) -> Result<csv::Reader<File>> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    Ok(csv::ReaderBuilder::new().delimiter(b'\t').from_reader(file))
}

fn tsv_output(
    path: &Path,
    fill: impl FnOnce(&mut csv::Writer<File>) -> csv::Result<()>,
) -> Result<()> {
    write_atomic(path, |temp| {
        let file = File::create(temp).map_err(|e| Error::io(path, e))?;
        let mut writer = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
        fill(&mut writer).map_err(|e| table_error(path, e))?;
        writer.flush().map_err(|e| Error::io(path, e))
    })
}

fn initial_labels(path: &Path, ids: &[String]) -> Result<Vec<u32>> {
    let mut csv = tsv_input(path)?;
    let header = csv.headers().map_err(|e| table_error(path, e))?;
    if header.len() != 2 || !matches!(header.get(0), Some("id" | "barcode")) {
        return Err(Error::invalid(
            "initial memberships require a two-column TSV beginning with id or barcode",
        ));
    }
    let mut result = Vec::new();
    for (row, record) in csv.records().enumerate() {
        let record = record.map_err(|e| table_error(path, e))?;
        if ids.get(row).is_none_or(|expected| expected != &record[0]) {
            return Err(Error::invalid(
                "initial membership TSV cell identifiers must match the ordered graph",
            ));
        }
        result.push(record[1].parse().map_err(|e| table_error(path, e))?);
    }
    if result.len() != ids.len() {
        return Err(Error::invalid("initial memberships omit cells"));
    }
    Ok(result)
}

fn embedding_output(
    path: &Path,
    ids: &[String],
    prefix: &str,
    result: &EmbeddingResult,
) -> Result<()> {
    let n = result.n_components;
    tsv_output(path, |w| {
        w.write_record(
            std::iter::once("id".to_owned()).chain((1..=n).map(|i| format!("{prefix}{i}"))),
        )?;
        for (id, row) in ids.iter().zip(result.coordinates.chunks_exact(n)) {
            w.write_record(std::iter::once(id.clone()).chain(row.iter().map(f32::to_string)))?;
        }
        Ok(())
    })
}

fn table_error(path: &Path, message: impl std::fmt::Display) -> Error {
    Error::invalid(format!("{}: {message}", path.display()))
}
