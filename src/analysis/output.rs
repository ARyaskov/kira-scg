use super::*;
use crate::output::{write_atomic, write_json};
use std::{fs, path::Path};

fn table(
    path: &Path,
    fill: impl FnOnce(&mut csv::Writer<fs::File>) -> std::result::Result<(), csv::Error>,
) -> Result<()> {
    let file = fs::File::create(path).map_err(|e| Error::io(path, e))?;
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
    fill(&mut w).map_err(|e| Error::invalid(e.to_string()))?;
    w.flush().map_err(|e| Error::io(path, e))
}
fn matrix(
    path: &Path,
    ids: impl Iterator<Item = String>,
    prefix: &str,
    k: usize,
    values: &[f32],
) -> Result<()> {
    table(path, |w| {
        w.write_record(
            std::iter::once("id".to_string()).chain((1..=k).map(|i| format!("{prefix}{i}"))),
        )?;
        for (id, row) in ids.zip(values.chunks_exact(k)) {
            w.write_record(std::iter::once(id).chain(row.iter().map(f32::to_string)))?;
        }
        Ok(())
    })
}
/// Publish only a complete result directory, never merge runs.
pub fn write(path: &Path, r: &AnalysisResult) -> Result<()> {
    if path.try_exists().map_err(|e| Error::io(path, e))? {
        return Err(Error::invalid("analysis output must be a new directory"));
    }
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| Error::io(parent, e))?;
    }
    write_atomic(path, |root| {
        let start = Instant::now();
        for dir in [
            "qc",
            "hvg",
            "pca",
            "neighbors",
            "graph",
            "clustering",
            "embedding",
            "markers",
            "annotation",
        ] {
            fs::create_dir_all(root.join(dir)).map_err(|e| Error::io(root, e))?;
        }
        let data = &r.qc.dataset;
        let ids = || data.cells().iter().map(|v| v.id.to_string());
        let genes = data.genes();
        let p =
            r.qc.pca
                .as_ref()
                .ok_or_else(|| Error::invalid("missing PCA"))?;
        let k = p.explained_variance.len();
        write_json(&root.join("config.json"), &r.config)?;
        if r.config.checkpoint {
            checkpoint::save(
                &root.join("pca/checkpoint.bin"),
                &r.qc,
                &r.config,
                &r.scaling,
                &r.diagnostics,
            )?;
        }
        write_json(&root.join("qc/summary.json"), &r.filter)?;
        write_json(&root.join("qc/retained.json"), &r.qc.summary)?;
        write_json(&root.join("pca/diagnostics.json"), &r.diagnostics)?;
        write_json(&root.join("pca/scaling.json"), &r.scaling)?;
        write_json(
            &root.join("neighbors/summary.json"),
            &json!({"method":r.neighbors.method(),"k":r.neighbors.k(),"metric":r.neighbors.metric(),"nodes":r.neighbors.n_nodes()}),
        )?;
        write_json(
            &root.join("graph/summary.json"),
            &json!({"snn":r.snn.diagnostics(),"pruned":r.pruned}),
        )?;
        write_json(&root.join("clustering/summary.json"), &r.clusters)?;
        write_json(&root.join("annotation/annotations.json"), &r.annotations)?;
        if let Some(m) = &r.markers {
            table(&root.join("markers/markers.tsv"), |w| {
                w.write_record([
                    "cluster",
                    "gene_id",
                    "gene_name",
                    "avg_log2FC",
                    "pct.1",
                    "pct.2",
                    "p_val",
                    "p_val_adj",
                    "auroc",
                    "family_size",
                ])?;
                for contrast in &m.contrasts {
                    for marker in &contrast.markers {
                        let gene = &genes[marker.gene];
                        let e = marker.effect;
                        w.serialize((
                            contrast.comparison.group,
                            gene.id.as_ref(),
                            gene.name.as_ref(),
                            e.log2_fold_change,
                            e.group.detected_fraction,
                            e.reference.detected_fraction,
                            marker.p_value,
                            marker.p_adjusted,
                            marker.auroc,
                            contrast.n_tests,
                        ))?;
                    }
                }
                Ok(())
            })?;
        }
        if r.config.tables {
            table(&root.join("qc/cells.tsv"), |w| {
                w.write_record(["barcode", "counts", "detected", "mt_fraction"])?;
                let qc = &r.qc.cell_qc;
                for (i, id) in ids().enumerate() {
                    w.serialize((id, qc.n_counts[i], qc.n_genes[i], qc.pct_mt[i]))?;
                }
                Ok(())
            })?;
            if let Some(h) = &r.qc.hvg {
                table(&root.join("hvg/genes.tsv"), |w| {
                    w.write_record([
                        "gene_id", "symbol", "n_cells", "mean", "variance", "vst", "rank",
                        "selected",
                    ])?;
                    for (i, g) in genes.iter().enumerate() {
                        w.serialize((
                            g.id.as_ref(),
                            g.name.as_ref(),
                            r.qc.gene_qc.n_cells[i],
                            h.means[i],
                            h.variances[i],
                            h.variances_norm.as_ref().map(|v| v[i]),
                            h.highly_variable_rank[i],
                            h.highly_variable[i],
                        ))?;
                    }
                    Ok(())
                })?;
            }
            matrix(&root.join("pca/embeddings.tsv"), ids(), "PC", k, &p.scores)?;
            table(&root.join("pca/loadings.tsv"), |w| {
                w.write_record(
                    std::iter::once("gene_id".to_string()).chain((1..=k).map(|i| format!("PC{i}"))),
                )?;
                for (j, &gene) in p.genes.iter().enumerate() {
                    w.write_record(
                        std::iter::once(genes[gene].id.to_string())
                            .chain((0..k).map(|i| p.components[i * p.genes.len() + j].to_string())),
                    )?;
                }
                Ok(())
            })?;
            table(&root.join("pca/variance.tsv"), |w| {
                w.write_record(["component", "variance", "ratio", "sd"])?;
                for i in 0..k {
                    w.serialize((
                        i + 1,
                        p.explained_variance[i],
                        p.explained_variance_ratio[i],
                        p.explained_variance[i].sqrt(),
                    ))?;
                }
                Ok(())
            })?;
            table(&root.join("clustering/clusters.tsv"), |w| {
                w.write_record(
                    std::iter::once("barcode".into()).chain(
                        r.clusters
                            .iter()
                            .map(|c| format!("{}_{}", r.config.cluster_key(), c.resolution)),
                    ),
                )?;
                for (i, id) in ids().enumerate() {
                    w.write_record(
                        std::iter::once(id)
                            .chain(r.clusters.iter().map(|c| c.memberships[i].to_string())),
                    )?;
                }
                Ok(())
            })?;
            for (name, e) in [
                ("umap", r.umap.as_ref().map(|u| &u.embedding)),
                ("tsne", r.tsne.as_ref()),
            ] {
                if let Some(e) = e {
                    matrix(
                        &root.join(format!("embedding/{name}.tsv")),
                        ids(),
                        name,
                        e.n_components,
                        &e.coordinates,
                    )?;
                }
            }
        }
        #[cfg(feature = "plots")]
        if let Some(cfg) = &r.config.plots {
            crate::visualization::render(
                &root.join("plots"),
                &r.qc,
                &r.clusters[0].memberships,
                r.umap
                    .as_ref()
                    .map(|u| (u.embedding.coordinates.as_slice(), u.embedding.n_components)),
                r.tsne
                    .as_ref()
                    .map(|t| (t.coordinates.as_slice(), t.n_components)),
                r.markers.as_ref(),
                cfg,
            )?;
        }
        write_json(
            &root.join("pipeline_step.json"),
            &json!({"schema":1,"stage":"analyze","tool":"kira-scg","version":env!("CARGO_PKG_VERSION"),"config":"config.json","summary":"summary.json"}),
        )?;
        #[cfg(feature = "hdf5-io")]
        if r.config.export_h5ad {
            crate::export::h5ad::export_analysis(&root.join("analysis.h5ad"), r)?;
        }
        write_json(
            &root.join("summary.json"),
            &json!({"version":env!("CARGO_PKG_VERSION"),"schema":1,"cells":data.n_cells(),"features":genes.len(),"clusters":r.clusters[0].cluster_sizes,"marker_contrasts":r.markers.as_ref().map_or(0,|v|v.contrasts.len()),"seconds":r.seconds,"output_seconds":start.elapsed().as_secs_f64()}),
        )
    })
}
