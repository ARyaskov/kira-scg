#![cfg(feature = "plots")]

use std::io::Read;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use flate2::read::ZlibDecoder;
use kira_scg::{
    filter::{FilterConfig, FilterOrder},
    hvg::HVGMode,
    input::load,
    normalize::NormalizeConfig,
    pca::PCAConfig,
    pipeline::{HvgConfig, PipelinePlan, QcResult, run},
    visualization::{Correlation, PlotConfig, render},
};

struct TempDir(PathBuf);

impl TempDir {
    fn new() -> Self {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        Self(std::env::temp_dir().join(format!("kira-plot-{}-{nonce}", std::process::id())))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        if self.0.exists() {
            std::fs::remove_dir_all(&self.0).unwrap();
        }
    }
}

fn fixture() -> QcResult {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/clean_10x");
    let data = load(&source).unwrap();
    run(
        data.dataset,
        &PipelinePlan {
            qc: FilterConfig {
                min_genes_per_cell: 0,
                max_pct_mt: 1.0,
                min_cells_per_gene: 0,
            },
            filter_order: FilterOrder::Simultaneous,
            mito_genes: None,
            threads: None,
            normalization: Some(NormalizeConfig {
                scale_factor: 10_000.0,
            }),
            retain_counts: true,
            report_cell_qc: false,
            hvg: Some(HvgConfig {
                mode: HVGMode::SeuratV3,
                top_n: 4,
                bins: 10,
            }),
            pca: Some(PCAConfig {
                components: 2,
                oversample: 2,
                power_iters: 1,
            }),
        },
    )
    .unwrap()
}

#[test]
fn renders_deterministic_scatter_png_and_native_summary_figures() {
    let temp = TempDir::new();
    let data = fixture();
    let settings = PlotConfig {
        width: 420,
        height: 320,
        max_points: 3,
        png: true,
        features: vec!["GeneA".into(), "ENSG000003".into()],
        label_clusters: true,
        cluster_order: vec![1, 0],
        correlation: Correlation::Spearman,
        ..Default::default()
    };
    let coordinates = [-1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, -1.0];
    let input = Some((coordinates.as_slice(), 2));
    render(&temp.0, &data, &[0, 1, 1, 0], input, input, None, &settings).unwrap();
    for stem in [
        "qc_violin",
        "qc_scatter",
        "hvg",
        "pca",
        "elbow",
        "pca_loadings",
        "pca_heatmap",
        "umap_clusters",
        "tsne_clusters",
        "feature_1_violin",
        "feature_2_ridge",
        "feature_1_embedding",
        "marker_heatmap",
        "marker_dotplot",
    ] {
        assert!(temp.0.join(format!("{stem}.svg")).is_file(), "{stem} SVG");
        assert!(temp.0.join(format!("{stem}.png")).is_file(), "{stem} PNG");
    }
    let svg = std::fs::read_to_string(temp.0.join("umap_clusters.svg")).unwrap();
    assert!(svg.contains("Plot samples 3 of 4 points"));
    assert!(svg.contains("Cluster 1"));
    assert!(svg.contains("UMAP 1"));
    let png = std::fs::read(temp.0.join("umap_clusters.png")).unwrap();
    assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
    assert_eq!(&png[16..20], &settings.width.to_be_bytes());
    assert_eq!(&png[20..24], &settings.height.to_be_bytes());
    let offset = 33;
    let size = u32::from_be_bytes(png[offset..][..4].try_into().unwrap()) as usize;
    assert_eq!(&png[offset + 4..offset + 8], b"IDAT");
    let mut rows = Vec::new();
    ZlibDecoder::new(&png[offset + 8..offset + 8 + size])
        .read_to_end(&mut rows)
        .unwrap();
    let stride = 3 * settings.width as usize + 1;
    assert_eq!(rows.len(), stride * settings.height as usize);
    assert!(rows.chunks_exact(stride).all(|row| row[0] == 0));
    assert!(
        rows.chunks_exact(stride)
            .any(|row| row[1..].iter().any(|&pixel| pixel < 255))
    );

    let duplicate = temp.0.join("duplicate");
    render(
        &duplicate,
        &data,
        &[0, 1, 1, 0],
        input,
        input,
        None,
        &settings,
    )
    .unwrap();
    assert_eq!(
        std::fs::read(duplicate.join("umap_clusters.png")).unwrap(),
        png
    );
    assert_eq!(
        std::fs::read_to_string(duplicate.join("umap_clusters.svg")).unwrap(),
        svg
    );
}

#[test]
fn rejects_misaligned_coordinates_and_unknown_features() {
    let temp = TempDir::new();
    let data = fixture();
    assert!(
        render(
            &temp.0,
            &data,
            &[0, 1],
            None,
            None,
            None,
            &PlotConfig::default()
        )
        .is_err()
    );
    assert!(
        render(
            &temp.0,
            &data,
            &[],
            Some((&[1., 2.], 2)),
            None,
            None,
            &PlotConfig::default()
        )
        .is_err()
    );
    let config = PlotConfig {
        features: vec!["unknown".into()],
        ..Default::default()
    };
    assert!(render(&temp.0, &data, &[], None, None, None, &config).is_err());
    assert!(!temp.0.exists());
}
