# Native analysis figures

The default Cargo feature `plots` enables headless SVG, PNG and PDF rendering.
It reuses the existing compression dependency and has no graphics server,
system font, R or Python dependency. PNG labels use a small ASCII bitmap
font. PDF uses the standard Helvetica and Helvetica-Bold fonts with
Windows-1252 text. Use SVG for labels outside that character set.

The public `visualization::render` function accepts a `QcResult`, optional
row-major embedding arrays paired with their column counts, cluster
memberships, and marker results. Pass an empty membership slice to omit
cluster-specific analysis. Embeddings must use the same rows and cell order
as the retained dataset. The renderer uses the first two coordinates of each
UMAP and t-SNE array. PCA plot axes use the zero-based `pca_components`
pair in the plot configuration.

```rust
use kira_scg::visualization::{PlotConfig, render};
use std::path::Path;

let config = PlotConfig {
    svg: true,
    png: true,
    features: vec!["GeneA".to_owned(), "ENSG000003".to_owned()],
    label_clusters: true,
    ..PlotConfig::default()
};

render(
    Path::new("results/plots"),
    &qc,
    &cluster_ids,
    Some((&umap_coordinates, 2)),
    None,
    Some(&markers),
    &config,
)?;
```

## Publication figures

Both `analyze` and the standalone `plot` command accept the same `plots`
object in their JSON configuration. This example makes a two-column
figure from available plots and exports SVG and PDF.

```json
{
  "plots": {
    "width": 560,
    "height": 360,
    "svg": true,
    "pdf": true,
    "theme": "publication",
    "show_legends": true,
    "label_clusters": true,
    "features": ["MS4A1"],
    "layout": {
      "columns": 2,
      "gap": 16,
      "title": "PBMC transcriptomes",
      "panels": [
        {"plot": "umap_clusters", "label": "A  Cell clusters"},
        {"plot": "feature_1_embedding", "label": "B  MS4A1 expression"},
        {"plot": "qc_violin", "label": "C  Detected genes"},
        {"plot": "marker_dotplot", "label": "D  Expression by cluster"}
      ]
    }
  }
}
```

- The layout writes `publication.svg`, `publication.png` or
  `publication.pdf` alongside the individually exported figures in the
  enabled formats. Use `"svg": false, "pdf": true` for PDF-only export.
- The PDF uses native vector paths for marks, shapes and axes and
  selectable text for labels. Page dimensions use one point per
  configured canvas unit. Scatter opacity is preserved in PDF viewers
  that support PDF 1.4 transparency.
- List output stems in row-major order. Layouts accept 1 to 16 panels.
  Titles and panel labels are optional. A panel referencing an unavailable
  figure reports its stem as an error. The example requires an embedding,
  cluster memberships, and the named gene.
- Aligned layouts share plot frame margins across panels, while each
  panel uses its own data limits. Set `layout.align_axes: false` for
  per-plot margins. Aligned panels require a width of at least 480 units.
  The composite figure may be up to 4096 units wide and high, including
  gaps and labels.
- `classic` preserves the default palette, `publication` uses a
  different categorical palette and heavier titles, and `monochrome`
  uses grayscale marks and heavier titles. `show_legends: false` hides
  scatter legends. `label_clusters` controls cluster centroid text
  independently.

## Figures

| Input | Output stems |
|---|---|
| Retained QC | `qc_violin`, `qc_total_violin`, `qc_mito_violin`, `qc_scatter`, `qc_mito_scatter` |
| HVG results | `hvg` |
| PCA results | `pca`, `pca_loadings`, `pca_heatmap`, `elbow`, `pca_explained_variance`, `pca_cumulative_variance` |
| UMAP or t-SNE | `umap_clusters`, `tsne_clusters`, and corresponding cell-type and metadata figures when available |
| Selected features | `feature_1_embedding`, `feature_1_violin`, `feature_1_ridge` and subsequent numbered figures, plus `gene_scatter` for the first two features |
| Markers or selected features with cluster memberships | `marker_heatmap` and `marker_dotplot` |

Scatter figures use a consistent cluster palette and optionally label
cluster centroids with numeric IDs. Colors cycle after twelve categories in
the publication theme and eight in the other themes. The optional
`color_by` field accepts a metadata column name. A `cell_type` column
produces its own embedding figure. Gene IDs take precedence over symbols.
Ambiguous symbols give an error.

PCA heatmaps show cells at both tails of the selected score component and
genes with positive and negative loadings. Heatmap Z-scores use the
retained cells' active expression scale. The dot plot scales area by
the fraction of positive active expression values and colors by group
mean in that same scale. Set `scale_marker_heatmap: false` to show
the original active scale instead of Z-scores. The optional
`feature_color_limits` pair sets fixed color limits for expression
embedding panels.

Violin and ridge figures use Gaussian smoothing over a 64-bin grid.
Pearson or tie-aware Spearman correlation uses all finite paired
observations regardless of figure point limits. Distribution, dot plot
and heatmap statistics use each displayed group's full expression data.
Cells drawn on scatter plots and marker heatmaps are sampled deterministically
by row position when a display limit applies. The figure reports the
display count, and the analysis inputs are unchanged. Violin, ridge and
dot plots limit the number of displayed groups to the image width.
`cluster_order` selects which groups appear first.

## Verification

Run `cargo test --locked --test visualization` to check figure generation
on a small 10x fixture. The test decodes the PNG image data, checks its
dimensions and visible marks, verifies byte-for-byte deterministic output,
and covers misaligned cell inputs. Publication tests inspect PDF paths,
selectable text and cross-reference offsets, and check panel placement
and output sizes. The PNG renderer limits the longest
image side to 4096 pixels. It holds an RGB image and one compressed
output buffer during encoding, then releases them before the next figure.
