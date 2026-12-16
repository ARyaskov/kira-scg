#![cfg(feature = "plots")]

use std::fs;
use std::io::{ErrorKind, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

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
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!("kira-plot-{}-{id}", std::process::id()));
            match fs::create_dir(&path) {
                Ok(()) => return Self(path),
                Err(error) if error.kind() == ErrorKind::AlreadyExists => continue,
                Err(error) => panic!("Failed to create {}: {error}", path.display()),
            }
        }
    }

    fn output(&self) -> PathBuf {
        self.0.join("output")
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        if self.0.exists() {
            fs::remove_dir_all(&self.0).unwrap();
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
    let out = temp.output();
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
    render(&out, &data, &[0, 1, 1, 0], input, input, None, &settings).unwrap();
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
        assert!(out.join(format!("{stem}.svg")).is_file(), "{stem} SVG");
        assert!(out.join(format!("{stem}.png")).is_file(), "{stem} PNG");
    }
    let svg = std::fs::read_to_string(out.join("umap_clusters.svg")).unwrap();
    assert!(svg.contains("Plot samples 3 of 4 points"));
    assert!(svg.contains("Cluster 1"));
    assert!(svg.contains("UMAP 1"));
    let png = std::fs::read(out.join("umap_clusters.png")).unwrap();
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

    let duplicate = out.join("duplicate");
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
    let out = temp.output();
    let data = fixture();
    assert!(
        render(
            &out,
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
            &out,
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
    assert!(render(&out, &data, &[], None, None, None, &config).is_err());
    assert!(!out.exists());
}

fn pdf_content(path: &Path) -> (Vec<u8>, String) {
    let pdf = std::fs::read(path).unwrap();
    assert!(pdf.starts_with(b"%PDF-1.4\n"));
    let marker = b"\nstream\n";
    let start = pdf.windows(marker.len()).position(|x| x == marker).unwrap() + marker.len();
    let metadata = std::str::from_utf8(&pdf[15..start]).unwrap();
    let length = metadata
        .split_once("/Length ")
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse::<usize>()
        .unwrap();
    let mut content = String::new();
    ZlibDecoder::new(&pdf[start..start + length])
        .read_to_string(&mut content)
        .unwrap();
    assert_eq!(&pdf[start + length..][..11], b"\nendstream\n");
    let trailer = std::str::from_utf8(&pdf[start + length..]).unwrap();
    let (xref, offset) = trailer.split_once("startxref\n").unwrap();
    let xref_offset: usize = offset.lines().next().unwrap().parse().unwrap();
    assert_eq!(&pdf[xref_offset..][..9], b"xref\n0 8\n");
    for (i, entry) in xref
        .split("xref\n0 8\n")
        .nth(1)
        .unwrap()
        .lines()
        .skip(1)
        .take(7)
        .enumerate()
    {
        let offset = entry[..10].parse::<usize>().unwrap();
        assert!(pdf[offset..].starts_with(format!("{} 0 obj\n", i + 1).as_bytes()));
    }
    (pdf, content)
}

#[test]
fn renders_aligned_publication_grid_with_native_pdf_paths_and_text() {
    let temp = TempDir::new();
    let out = temp.output();
    let data = fixture();
    let settings: PlotConfig = serde_json::from_value(serde_json::json!({
        "width": 480,
        "height": 300,
        "pdf": true,
        "png": true,
        "theme": "monochrome",
        "show_legends": false,
        "layout": {
            "columns": 2,
            "gap": 12,
            "title": "Quality & embedding",
            "panels": [
                {"plot": "umap_clusters", "label": "A (embedding)"},
                {"plot": "qc_violin", "label": "B"},
                {"plot": "qc_scatter", "label": "C"}
            ]
        }
    }))
    .unwrap();
    let coordinates = [-1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, -1.0];
    let umap = Some((coordinates.as_slice(), 2));
    render(&out, &data, &[0, 1, 1, 0], umap, None, None, &settings).unwrap();

    let (pdf, stream) = pdf_content(&out.join("publication.pdf"));
    assert!(
        pdf.windows(b"/MediaBox [0 0 996 714] /".len())
            .any(|w| w == b"/MediaBox [0 0 996 714] /")
    );
    assert!(
        !pdf.windows(b"/Subtype /Image".len())
            .any(|w| w == b"/Subtype /Image")
    );
    assert!(stream.contains("(Quality & embedding) Tj"));
    assert!(stream.contains(r"(A \(embedding\)) Tj"));
    assert!(stream.contains("(UMAP 1) Tj"));
    assert!(stream.contains("(Detected genes) Tj"));
    assert!(stream.contains("1 0 0 1 12 348.00 cm 0 0 480 300 re W n"));
    assert!(stream.contains("1 0 0 1 504 348.00 cm 0 0 480 300 re W n"));
    assert!(stream.contains("1 0 0 1 12 12.00 cm 0 0 480 300 re W n"));
    assert!(stream.contains("130.00 58.00 m 350.00 58.00 l S"));
    assert!(stream.contains("q /Alpha gs\n0.11765 0.11765 0.11765 rg\n"));
    assert!(stream.contains(" c\nh f\n"));
    assert!(stream.contains("h f*\n"));
    assert!(!stream.contains("(Cluster 1)"));

    let svg = std::fs::read_to_string(out.join("publication.svg")).unwrap();
    assert!(svg.contains("Quality &amp; embedding"));
    assert!(svg.contains("<svg x=\"12\" y=\"66\" width=\"480\" height=\"300\""));
    assert!(svg.contains("<svg x=\"504\" y=\"66\" width=\"480\" height=\"300\""));
    let png = std::fs::read(out.join("publication.png")).unwrap();
    assert_eq!(&png[16..20], &996u32.to_be_bytes());
    assert_eq!(&png[20..24], &714u32.to_be_bytes());
}

#[test]
fn accepts_pdf_only_and_rejects_unavailable_layout_panels() {
    let temp = TempDir::new();
    let out = temp.output();
    let data = fixture();
    let mut settings: PlotConfig = serde_json::from_value(serde_json::json!({
        "svg": false,
        "pdf": true,
        "layout": {
            "columns": 1,
            "panels": [{"plot": "umap_clusters"}]
        }
    }))
    .unwrap();
    let err = render(&out, &data, &[], None, None, None, &settings).unwrap_err();
    assert!(err.to_string().contains("umap_clusters"));
    assert!(!out.join("publication.pdf").exists());

    settings.layout = None;
    render(&out, &data, &[], None, None, None, &settings).unwrap();
    let (_, stream) = pdf_content(&out.join("qc_scatter.pdf"));
    assert!(stream.contains("(Quality control) Tj"));
    assert!(!out.join("qc_scatter.svg").exists());
    assert!(!out.join("qc_scatter.png").exists());
}
