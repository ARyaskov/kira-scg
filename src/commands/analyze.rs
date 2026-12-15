use kira_scg::{
    Error, Result,
    analysis::{self, Config},
    annotation,
    cli::AnalyzeArgs,
    input,
    metadata::ImportOptions,
    pipeline,
};
use std::{fs, time::Instant};

pub fn run(args: AnalyzeArgs) -> Result<()> {
    if args.cluster_key.is_some() {
        return Err(Error::invalid("--cluster-key applies to annotate or plot"));
    }
    let c = configuration(&args)?;
    if args.out.exists() {
        return Err(Error::invalid("choose a new output directory"));
    }
    let start = Instant::now();
    let data = load_dataset(&args)?;
    pipeline::log_step("load", start, "");
    let load = start.elapsed().as_secs_f64();
    let mut result = analysis::run_with_checkpoint(data, c, args.resume.as_deref())?;
    result.seconds.insert("load", load);
    analysis::write(&args.out, &result)
}

pub(super) fn configuration(args: &AnalyzeArgs) -> Result<Config> {
    let mut c: Config = match &args.config {
        Some(path) => Config::from_json(&fs::read(path).map_err(|e| Error::io(path, e))?)?,
        None => Config::default(),
    };
    if let Some(v) = args.threads {
        c.threads = Some(v)
    }
    if let Some(v) = args.seed {
        c.seed = v
    }
    if let Some(v) = args.initial_min_cells {
        c.filter.initial_min_cells = v
    }
    if let Some(v) = args.initial_min_genes {
        c.filter.initial_min_genes = v
    }
    if args.features_first {
        c.filter.initial_cells_first = false;
    }
    if let Some(v) = args.min_genes_exclusive {
        c.filter.min_genes = v;
        c.filter.strict_min = true;
    }
    if let Some(v) = args.max_genes_exclusive {
        c.filter.max_genes = v;
        c.filter.strict_max = true;
    }
    if let Some(v) = args.max_mt_exclusive {
        c.filter.max_mt = v;
        c.filter.strict_mt = true;
    }
    if let Some(v) = args.scale_factor {
        c.scale_factor = v
    }
    if let Some(v) = args.hvg_top {
        c.hvg_top = v
    }
    if let Some(v) = args.scale_max {
        c.scaling.clip_max = Some(v)
    }
    if let Some(v) = args.pca_components {
        c.components = v;
    }
    if let Some(v) = args.neighbors {
        c.neighbors.k = v
    }
    if let Some(v) = args.neighbor_method {
        c.neighbors.method = v
    }
    if let Some(v) = args.metric {
        c.neighbors.metric = v
    }
    if let Some(v) = args.snn_prune {
        c.prune = v
    }
    if let Some(v) = args.cluster_method {
        c.clustering.method = v
    }
    if let Some(v) = args.resolution {
        c.clustering.resolution = v
    }
    if args.stable_clustering {
        c.stable_clustering = true;
    }
    if let Some(v) = args.random_starts {
        c.clustering.random_starts = v
    }
    if let Some(v) = args.umap_neighbors {
        c.umap.get_or_insert_default().n_neighbors = v
    }
    if let Some(v) = args.umap_min_dist {
        c.umap.get_or_insert_default().min_dist = v
    }
    if let Some(v) = args.umap_metric {
        c.umap_metric = v
    }
    if args.no_umap {
        c.umap = None
    }
    if args.tsne {
        c.tsne.get_or_insert_default();
    }
    if args.no_markers {
        c.markers = false
    }
    if let Some(v) = args.marker_direction {
        c.marker_direction = v
    }
    if let Some(v) = args.marker_adjust_method {
        c.marker_adjustment = v
    }
    if args.no_h5ad {
        c.export_h5ad = false
    }
    if args.no_tables {
        c.tables = false
    }
    if !args.regress.is_empty() {
        c.regress.clone_from(&args.regress);
    }
    if let Some(path) = &args.signatures {
        c.signatures = annotation::read(path)?;
    }
    if let Some(dims) = &args.dims {
        let err = || Error::invalid("expected a one-based inclusive PC range such as 1:10");
        let (start, end) = dims.split_once(':').ok_or_else(err)?;
        let lo = start.parse::<usize>().map_err(|_| err())?;
        let hi = end.parse::<usize>().map_err(|_| err())?;
        if lo == 0
            || lo > hi
            || hi > c.components
            || hi > c.memory_budget_bytes / size_of::<usize>()
        {
            return Err(err());
        }
        c.neighbors.dimensions = (lo - 1..hi).collect();
    }
    #[cfg(feature = "plots")]
    if let Some(mode) = &args.plots {
        let plots = c.plots.get_or_insert_default();
        plots.svg = mode != "png";
        plots.png = mode != "svg";
    }
    c.checkpoint |= args.checkpoint;
    c.resolve()?;
    Ok(c)
}

pub(super) fn load_dataset(args: &AnalyzeArgs) -> Result<kira_scg::types::Dataset> {
    let mut data = input::load_with_options(&args.input, args.expression.options()?)?.dataset;
    if let Some(path) = &args.metadata {
        let numeric = args.numeric.iter().map(String::as_str).collect::<Vec<_>>();
        data.import_cell_metadata(
            path,
            &ImportOptions {
                numeric: &numeric,
                ..Default::default()
            },
        )?;
    }
    Ok(data)
}
