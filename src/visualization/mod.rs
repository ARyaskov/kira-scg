//! Headless SVG, PNG and PDF reports for retained single-cell analysis results.

mod canvas;
mod distribution;
mod layout;
mod pdf;

use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

use serde::{Deserialize, Serialize};

use crate::stats::{Moments, cell_range};
use crate::{
    Error, Result,
    markers::MarkerResults,
    metadata::Column,
    pipeline::QcResult,
    types::{Dataset, ExpressionScale},
};
use canvas::{Canvas, Color, INK, blend};

const CLASSIC_PALETTE: [Color; 8] = [
    [0, 114, 178],
    [213, 94, 0],
    [0, 158, 115],
    [204, 121, 167],
    [230, 159, 0],
    [86, 180, 233],
    [127, 64, 0],
    [0, 0, 0],
];
const MISSING: Color = [188, 192, 201];

pub use layout::{FigureLayout, FigurePanel};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Theme {
    #[default]
    Classic,
    Publication,
    Monochrome,
}

impl Theme {
    fn category(self, id: u32) -> Color {
        const PUBLICATION: [Color; 12] = [
            [51, 34, 136],
            [204, 102, 119],
            [17, 119, 51],
            [136, 34, 85],
            [153, 119, 0],
            [68, 119, 170],
            [51, 153, 153],
            [0, 0, 0],
            [230, 95, 0],
            [134, 91, 172],
            [145, 98, 58],
            [118, 146, 19],
        ];
        const SHADES: [u8; 8] = [30, 133, 68, 183, 101, 210, 156, 0];
        let i = id as usize % CLASSIC_PALETTE.len();
        match self {
            Self::Classic => CLASSIC_PALETTE[i],
            Self::Publication => PUBLICATION[id as usize % PUBLICATION.len()],
            Self::Monochrome => [SHADES[i]; 3],
        }
    }

    fn gradient(self, fraction: f64) -> Color {
        let light = match self {
            Self::Classic => [231, 240, 251],
            Self::Publication => [239, 237, 248],
            Self::Monochrome => [238, 238, 238],
        };
        blend(light, self.category(0), fraction)
    }

    fn missing(self) -> Color {
        if self == Self::Monochrome {
            [192; 3]
        } else {
            MISSING
        }
    }
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Correlation {
    None,
    #[default]
    Pearson,
    Spearman,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(default)]
pub struct PlotConfig {
    pub width: u32,
    pub height: u32,
    pub max_points: usize,
    pub point_radius: f64,
    pub opacity: f64,
    pub svg: bool,
    pub png: bool,
    pub pdf: bool,
    pub theme: Theme,
    pub show_legends: bool,
    pub layout: Option<FigureLayout>,
    pub label_clusters: bool,
    /// Component numbers are zero-based.
    pub pca_components: [usize; 2],
    pub features: Vec<String>,
    pub top_genes: usize,
    pub color_by: Option<String>,
    /// Fixed color limits for feature expression scatters.
    pub feature_color_limits: Option<[f64; 2]>,
    pub correlation: Correlation,
    pub scale_marker_heatmap: bool,
    pub cluster_order: Vec<u32>,
}

impl Default for PlotConfig {
    fn default() -> Self {
        Self {
            width: 880,
            height: 580,
            max_points: 12_000,
            point_radius: 2.1,
            opacity: 0.72,
            svg: true,
            png: false,
            pdf: false,
            theme: Theme::Classic,
            show_legends: true,
            layout: None,
            label_clusters: false,
            pca_components: [0, 1],
            features: Vec::new(),
            top_genes: 12,
            color_by: None,
            feature_color_limits: None,
            correlation: Correlation::default(),
            scale_marker_heatmap: true,
            cluster_order: Vec::new(),
        }
    }
}

impl PlotConfig {
    fn check(&self) -> Result<()> {
        if !(320..=4096).contains(&self.width)
            || !(240..=4096).contains(&self.height)
            || !(1..=250_000).contains(&self.max_points)
            || !(0.5..=20.0).contains(&self.point_radius)
            || !(0.0..=1.0).contains(&self.opacity)
            || (!self.svg && !self.png && !self.pdf)
            || self.top_genes > 100
            || self.features.len() > 100
            || self
                .feature_color_limits
                .is_some_and(|[min, max]| !min.is_finite() || !max.is_finite() || min >= max)
        {
            return Err(Error::invalid(
                "invalid plot formats, dimensions, point limits, radius, opacity or feature count",
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct Frame {
    left: f64,
    right: f64,
    top: f64,
    bottom: f64,
}

impl Frame {
    fn new(c: &PlotConfig, right_margin: f64) -> Self {
        let align = c.layout.as_ref().is_some_and(|layout| layout.align_axes);
        Self {
            left: if align { 130.0 } else { 65.0 },
            right: f64::from(c.width) - if align { 130.0 } else { right_margin },
            top: 56.0,
            bottom: f64::from(c.height) - 58.0,
        }
    }

    fn with_left(mut self, left: f64) -> Self {
        self.left = self.left.max(left);
        self
    }

    fn pos(self, x: f64, y: f64) -> (f64, f64) {
        (
            self.left + x * (self.right - self.left),
            self.bottom - y * (self.bottom - self.top),
        )
    }

    fn axes(self, canvas: &mut Canvas, x: &str, y: &str) {
        canvas.line((self.left, self.top), (self.left, self.bottom), INK);
        canvas.line((self.left, self.bottom), (self.right, self.bottom), INK);
        canvas.text(self.left, self.bottom + 36.0, x);
        canvas.text(self.left, self.top - 9.0, y);
    }

    fn ticks(self, canvas: &mut Canvas, x: Limits, y: Limits) {
        for i in 0..=4 {
            let v = f64::from(i) / 4.0;
            let (px, py) = self.pos(v, 0.0);
            canvas.line((px, py), (px, py + 4.0), INK);
            canvas.text(px - 12.0, py + 19.0, &number(x.value(v)));
            let (px, py) = self.pos(0.0, v);
            canvas.line((px - 5.0, py), (px, py), INK);
            canvas.text(5.0, py + 3.0, &number(y.value(v)));
        }
    }
}

fn number(x: f64) -> String {
    if (x != 0.0 && x.abs() < 0.01) || x.abs() >= 10_000.0 {
        format!("{x:.1e}")
    } else {
        format!("{x:.2}")
    }
}

#[derive(Clone, Copy)]
struct Limits {
    min: f64,
    max: f64,
}

impl Limits {
    fn new(values: impl Iterator<Item = f64>) -> Self {
        let (mut min, mut max) = values
            .filter(|v| v.is_finite())
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| {
                (a.min(v), b.max(v))
            });
        if !min.is_finite() {
            min = 0.0;
            max = 1.0;
        }
        if min == max {
            let delta = (min.abs() * 0.01).max(0.5);
            min = (min - delta).max(-f64::MAX);
            max = (max + delta).min(f64::MAX);
        }
        Self { min, max }
    }
    fn unit(self, x: f64) -> f64 {
        let d = self.max - self.min;
        if d.is_finite() {
            (x - self.min) / d
        } else {
            (x * 0.5 - self.min * 0.5) / (self.max * 0.5 - self.min * 0.5)
        }
    }
    fn value(self, t: f64) -> f64 {
        self.min * (1.0 - t) + self.max * t
    }
}

fn sample(n: usize, max: usize) -> impl Iterator<Item = usize> {
    let k = n.min(max);
    (0..k).map(move |i| ((i as u128 * n as u128) / k as u128) as usize)
}

enum Colors<'a> {
    Solid,
    Group(&'a [u32], &'a [(u32, String)], bool),
    Value(&'a [f64], &'a str, Option<Limits>),
}

struct Scatter<'a> {
    title: &'a str,
    axes: (&'a str, &'a str),
    points: &'a [(f64, f64)],
    colors: Colors<'a>,
    correlation: Correlation,
}

struct Renderer<'a> {
    config: &'a PlotConfig,
    out: &'a Path,
    figure: Option<layout::Figure<'a>>,
}

impl Renderer<'_> {
    fn save(&self, stem: &str, canvas: Canvas) -> Result<()> {
        if let Some(figure) = &self.figure {
            figure.add(stem, &canvas);
        }
        canvas.save(self.out, stem)
    }

    fn scatter(&self, stem: &str, info: Scatter<'_>) -> Result<()> {
        let c = self.config;
        let mut canvas = Canvas::new(c);
        canvas.title(18.0, 23.0, info.title);
        let frame = Frame::new(
            c,
            if !c.show_legends || matches!(info.colors, Colors::Solid) {
                28.0
            } else {
                130.0
            },
        );
        let x = Limits::new(info.points.iter().map(|point| point.0));
        let y = Limits::new(info.points.iter().map(|point| point.1));
        frame.axes(&mut canvas, info.axes.0, info.axes.1);
        frame.ticks(&mut canvas, x, y);
        let range = match info.colors {
            Colors::Value(values, _, limits) => {
                limits.unwrap_or_else(|| Limits::new(values.iter().copied()))
            }
            _ => Limits { min: 0.0, max: 1.0 },
        };
        for i in sample(info.points.len(), c.max_points) {
            let (a, b) = info.points[i];
            if !a.is_finite() || !b.is_finite() {
                continue;
            }
            let color = match info.colors {
                Colors::Group(ids, _, _) => c.theme.category(ids[i]),
                Colors::Value(values, _, _) if values[i].is_finite() => {
                    c.theme.gradient(range.unit(values[i]))
                }
                Colors::Value(..) => c.theme.missing(),
                Colors::Solid => c.theme.category(0),
            };
            canvas.point(
                frame.pos(x.unit(a), y.unit(b)),
                c.point_radius,
                color,
                c.opacity,
            );
        }
        self.legend(&mut canvas, frame, (x, y, range), &info);
        if info.points.len() > c.max_points {
            canvas.text(
                frame.left + 70.0,
                38.0,
                &format!(
                    "Plot samples {} of {} points",
                    c.max_points,
                    info.points.len()
                ),
            );
        }
        if let Some((label, r)) = correlation(info.points, info.correlation) {
            canvas.text(
                frame.left,
                frame.bottom + 50.0,
                &format!("{label} = {r:.3}"),
            );
        }
        self.save(stem, canvas)
    }

    fn legend(
        &self,
        canvas: &mut Canvas,
        frame: Frame,
        (x, y, range): (Limits, Limits, Limits),
        info: &Scatter<'_>,
    ) {
        match &info.colors {
            Colors::Group(ids, legend, centroids) => {
                let max = ((frame.bottom - frame.top) / 16.0) as usize;
                if self.config.show_legends {
                    for (i, (id, label)) in legend.iter().take(max).enumerate() {
                        let py = frame.top + i as f64 * 16.0;
                        canvas.point(
                            (frame.right + 11.0, py + 1.0),
                            3.2,
                            self.config.theme.category(*id),
                            1.0,
                        );
                        canvas.text(frame.right + 18.0, py + 5.0, &shorten(label, 15));
                    }
                    if legend.len() > max {
                        canvas.text(
                            frame.right + 7.0,
                            frame.bottom + 12.0,
                            &format!("+{} groups", legend.len() - max),
                        );
                    }
                }
                if *centroids {
                    let mut means = BTreeMap::<u32, (Moments, Moments)>::new();
                    for (&id, &(px, py)) in ids.iter().zip(info.points) {
                        if px.is_finite() && py.is_finite() {
                            let (a, b) = means.entry(id).or_default();
                            a.push(px);
                            b.push(py);
                        }
                    }
                    let mut placed = Vec::<(f64, f64, f64)>::new();
                    for (id, _) in legend.iter().take(max) {
                        if let Some(&(a, b)) = means.get(id) {
                            let (px, py) = frame.pos(
                                x.unit(a.mean().unwrap_or_default()),
                                y.unit(b.mean().unwrap_or_default()),
                            );
                            let text = id.to_string();
                            let width = text.len() as f64 * 8.0 + 6.0;
                            if frame.right - frame.left < width {
                                continue;
                            }
                            let left = (px - width / 2.0).clamp(frame.left, frame.right - width);
                            let top = (py - 8.0).clamp(frame.top, frame.bottom - 16.0);
                            // Move the caption away from compact groups that it could hide.
                            let sx = a.population_variance().unwrap_or_default().sqrt()
                                * (frame.right - frame.left)
                                / (x.max - x.min);
                            let sy = b.population_variance().unwrap_or_default().sqrt()
                                * (frame.bottom - frame.top)
                                / (y.max - y.min);
                            let compact = sx < width / 2.0 && sy < 8.0;
                            for offset in usize::from(compact)..=max {
                                let step = offset.div_ceil(2) as f64 * 17.0;
                                let y = top + if offset % 2 == 0 { step } else { -step };
                                if y < frame.top
                                    || y + 16.0 > frame.bottom
                                    || placed.iter().any(|&(l, r, t)| {
                                        left < r && left + width > l && (t - y).abs() < 16.0
                                    })
                                {
                                    continue;
                                }
                                if offset > 0 {
                                    canvas.line((px, py), (left + width / 2.0, y + 8.0), INK);
                                }
                                canvas.rect(left, y, width, 16.0, [255; 3]);
                                canvas.text(left + 3.0, y + 12.0, &text);
                                placed.push((left, left + width, y));
                                break;
                            }
                        }
                    }
                }
            }
            Colors::Value(_, label, _) if self.config.show_legends => {
                canvas.text(frame.right + 10.0, frame.top - 8.0, &shorten(label, 18));
                for i in 0..32 {
                    canvas.rect(
                        frame.right + 10.0,
                        frame.top + f64::from(i) * 3.0,
                        10.0,
                        3.2,
                        self.config.theme.gradient(1.0 - f64::from(i) / 31.0),
                    );
                }
                canvas.text(frame.right + 24.0, frame.top + 8.0, &number(range.max));
                canvas.text(frame.right + 24.0, frame.top + 96.0, &number(range.min));
            }
            Colors::Solid | Colors::Value(..) => {}
        }
    }

    fn metadata(
        &self,
        stem: &str,
        mut info: Scatter<'_>,
        column: &Column,
        label: &str,
    ) -> Result<()> {
        match column {
            Column::Categorical(c) => {
                let missing_id = c.categories().len() as u32;
                let ids: Vec<_> = c
                    .codes()
                    .iter()
                    .map(|&x| u32::try_from(x).unwrap_or(missing_id))
                    .collect();
                let mut legend: Vec<_> = c
                    .categories()
                    .iter()
                    .enumerate()
                    .map(|(i, s)| (i as u32, s.clone()))
                    .collect();
                if ids.contains(&missing_id) {
                    legend.push((missing_id, "Missing".into()));
                }
                self.scatter(
                    stem,
                    Scatter {
                        colors: Colors::Group(&ids, &legend, false),
                        ..info
                    },
                )
            }
            _ => {
                let values = numeric(column);
                info.correlation = Correlation::None;
                self.scatter(
                    stem,
                    Scatter {
                        colors: Colors::Value(&values, label, None),
                        ..info
                    },
                )
            }
        }
    }
}

fn numeric(column: &Column) -> Vec<f64> {
    fn nullable<T: Copy>(x: &[T], mask: &[bool], map: impl Fn(T) -> f64) -> Vec<f64> {
        x.iter()
            .zip(mask)
            .map(|(&v, &missing)| if missing { f64::NAN } else { map(v) })
            .collect()
    }
    match column {
        Column::Numeric(values) => values.clone(),
        Column::Integer(values) => values.iter().map(|&x| x as f64).collect(),
        Column::Unsigned(values) => values.iter().map(|&x| x as f64).collect(),
        Column::Boolean(values) => values.iter().map(|&x| f64::from(u8::from(x))).collect(),
        Column::NullableInteger(values, mask) => nullable(values, mask, |x| x as f64),
        Column::NullableUnsigned(values, mask) => nullable(values, mask, |x| x as f64),
        Column::NullableBoolean(values, mask) => nullable(values, mask, |x| f64::from(u8::from(x))),
        Column::Categorical(_) => {
            unreachable!("categorical columns are rendered with a categorical legend")
        }
    }
}

fn shorten(name: &str, max: usize) -> String {
    name.chars().take(max).collect()
}

fn correlation(points: &[(f64, f64)], mode: Correlation) -> Option<(&'static str, f64)> {
    if matches!(mode, Correlation::None) {
        return None;
    }
    let (mut a, mut b): (Vec<_>, Vec<_>) = points
        .iter()
        .copied()
        .filter(|(x, y)| x.is_finite() && y.is_finite())
        .unzip();
    if a.len() < 2 {
        return None;
    }
    let label = if matches!(mode, Correlation::Spearman) {
        for values in [&mut a, &mut b] {
            let mut indices: Vec<_> = (0..values.len()).collect();
            indices.sort_unstable_by(|&i, &j| values[i].total_cmp(&values[j]));
            let mut start = 0;
            while start < indices.len() {
                let end = start
                    + indices[start..].partition_point(|&i| values[i] == values[indices[start]]);
                for &i in &indices[start..end] {
                    values[i] = (start + 1 + end) as f64 / 2.0;
                }
                start = end;
            }
        }
        "Spearman rho"
    } else {
        "Pearson r"
    };
    let moments = |values: &[f64]| {
        let mut m = Moments::default();
        for &value in values {
            m.push(value);
        }
        (
            m.mean().unwrap_or_default(),
            m.sample_variance().unwrap_or_default().sqrt(),
        )
    };
    let (am, asd) = moments(&a);
    let (bm, bsd) = moments(&b);
    let r = a
        .iter()
        .zip(&b)
        .map(|(&x, &y)| ((x - am) / asd) * ((y - bm) / bsd))
        .sum::<f64>()
        / (a.len() - 1) as f64;
    r.is_finite().then_some((label, r.clamp(-1.0, 1.0)))
}

fn groups(ids: &[u32], order: &[u32]) -> Vec<(u32, Vec<usize>)> {
    let mut map = BTreeMap::<u32, Vec<usize>>::new();
    for (cell, &id) in ids.iter().enumerate() {
        map.entry(id).or_default().push(cell);
    }
    let mut groups = Vec::with_capacity(map.len());
    for id in order {
        if let Some(cells) = map.remove(id) {
            groups.push((*id, cells));
        }
    }
    groups.extend(map);
    groups
}

fn feature(data: &Dataset, gene: usize, cell: usize) -> f64 {
    let matrix = data.matrix();
    let range = cell_range(matrix, cell);
    matrix.row_idx()[range.clone()]
        .binary_search(&(gene as u32))
        .ok()
        .map_or(0.0, |pos| f64::from(matrix.values()[range.start + pos]))
}

fn expression(data: &Dataset) -> &'static str {
    match data.expression().scale {
        ExpressionScale::RawIntegerCounts | ExpressionScale::RawRealCounts => "Raw counts",
        ExpressionScale::Log1pNormalized { .. } => "Log-normalized expression",
        ExpressionScale::LibrarySizeNormalized { .. } => "Normalized expression",
        _ => "Active expression",
    }
}

fn coordinates(
    values: &[f32],
    dims: usize,
    axes: [usize; 2],
    cells: usize,
) -> Result<Vec<(f64, f64)>> {
    let [a, b] = axes;
    if a >= dims || b >= dims || cells.checked_mul(dims) != Some(values.len()) {
        return Err(Error::invalid(
            "plot dimensions do not match retained cells and selected coordinates",
        ));
    }
    Ok(values
        .chunks_exact(dims)
        .map(|p| (f64::from(p[a]), f64::from(p[b])))
        .collect())
}

/// Render figures for all completed stages available in the input.
pub fn render(
    out: &Path,
    data: &QcResult,
    memberships: &[u32],
    umap: Option<(&[f32], usize)>,
    tsne: Option<(&[f32], usize)>,
    markers: Option<&MarkerResults>,
    config: &PlotConfig,
) -> Result<()> {
    config.check()?;
    let dataset = &data.dataset;
    let cells = dataset.n_cells();
    let qc = &data.cell_qc;
    if [qc.n_counts.len(), qc.n_genes.len(), qc.pct_mt.len()]
        .into_iter()
        .any(|len| len != cells)
        || (!memberships.is_empty() && memberships.len() != cells)
    {
        return Err(Error::invalid(
            "plot inputs do not align with the retained cells",
        ));
    }
    let selected = select_features(dataset, &config.features)?;
    let metadata = config
        .color_by
        .as_deref()
        .map(|name| {
            dataset
                .cell_metadata()
                .column(name)
                .ok_or_else(|| Error::invalid(format!("missing plot metadata column {name:?}")))
        })
        .transpose()?;
    let umap = umap
        .map(|(data, d)| coordinates(data, d, [0, 1], cells))
        .transpose()?;
    let tsne = tsne
        .map(|(data, d)| coordinates(data, d, [0, 1], cells))
        .transpose()?;
    let figure = config
        .layout
        .as_ref()
        .map(|layout| layout::Figure::new(layout, config))
        .transpose()?;
    std::fs::create_dir_all(out).map_err(|e| Error::io(out, e))?;
    let render = Renderer {
        config,
        out,
        figure,
    };
    let groups = groups(memberships, &config.cluster_order);
    let legend: Vec<_> = groups
        .iter()
        .map(|(id, _)| (*id, format!("Cluster {id}")))
        .collect();
    let colors = || {
        if memberships.is_empty() {
            Colors::Solid
        } else {
            Colors::Group(memberships, &legend, config.label_clusters)
        }
    };

    let qc_plots = [
        (
            "Detected genes",
            "qc_violin",
            qc.n_genes.iter().map(|&x| f64::from(x)).collect::<Vec<_>>(),
        ),
        ("Total counts", "qc_total_violin", qc.n_counts.clone()),
        (
            "Mitochondrial fraction",
            "qc_mito_violin",
            qc.pct_mt.iter().map(|&x| f64::from(x)).collect(),
        ),
    ];
    for (label, stem, values) in &qc_plots {
        render.distributions(stem, label, values, &[], false)?;
    }
    for (stem, x, y) in [("qc_scatter", 1, 0), ("qc_mito_scatter", 1, 2)] {
        let points: Vec<_> = qc_plots[x]
            .2
            .iter()
            .copied()
            .zip(qc_plots[y].2.iter().copied())
            .collect();
        render.scatter(
            stem,
            Scatter {
                title: "Quality control",
                axes: (qc_plots[x].0, qc_plots[y].0),
                points: &points,
                colors: colors(),
                correlation: config.correlation,
            },
        )?;
    }

    render.hvg(data)?;
    let pca = if let Some(pca) = &data.pca {
        let dims = pca.explained_variance.len();
        let axes = if dims == 1 && config.pca_components == [0, 1] {
            [0, 0]
        } else {
            config.pca_components
        };
        let points = coordinates(&pca.scores, dims, axes, cells)?;
        let x = format!("PC {}", axes[0] + 1);
        let y = format!("PC {}", axes[1] + 1);
        let info = Scatter {
            title: "Principal components",
            axes: (&x, &y),
            points: &points,
            colors: colors(),
            correlation: Correlation::None,
        };
        if let (Some(column), Some(name)) = (metadata, config.color_by.as_deref()) {
            render.metadata("pca", info, column, name)?;
        } else {
            render.scatter("pca", info)?;
        }
        render.pca_plots(dataset, pca, axes[0])?;
        Some(points)
    } else {
        None
    };

    for (stem, title, points) in [
        ("umap", "UMAP", umap.as_ref()),
        ("tsne", "t-SNE", tsne.as_ref()),
    ] {
        if let Some(points) = points {
            let x = format!("{title} 1");
            let y = format!("{title} 2");
            let info = || Scatter {
                title,
                axes: (&x, &y),
                points,
                colors: colors(),
                correlation: Correlation::None,
            };
            render.scatter(&format!("{stem}_clusters"), info())?;
            if let Some(column) = dataset.cell_metadata().column("cell_type") {
                render.metadata(&format!("{stem}_cell_types"), info(), column, "Cell type")?;
            }
            if let (Some(column), Some(name)) = (metadata, config.color_by.as_deref()) {
                render.metadata(&format!("{stem}_metadata"), info(), column, name)?;
            }
        }
    }

    if selected.len() >= 2 {
        let points: Vec<_> = (0..cells)
            .map(|cell| {
                (
                    feature(dataset, selected[0], cell),
                    feature(dataset, selected[1], cell),
                )
            })
            .collect();
        let x = format!(
            "{} ({})",
            dataset.genes()[selected[0]].name,
            expression(dataset)
        );
        let y = format!(
            "{} ({})",
            dataset.genes()[selected[1]].name,
            expression(dataset)
        );
        render.scatter(
            "gene_scatter",
            Scatter {
                title: "Gene expression relationship",
                axes: (&x, &y),
                points: &points,
                colors: colors(),
                correlation: config.correlation,
            },
        )?;
    }
    for (i, &gene) in selected.iter().enumerate() {
        let name = &dataset.genes()[gene].name;
        let label = format!("{name} ({})", expression(dataset));
        let values: Vec<_> = (0..cells)
            .map(|cell| feature(dataset, gene, cell))
            .collect();
        render.distributions(
            &format!("feature_{}_violin", i + 1),
            &label,
            &values,
            &groups,
            false,
        )?;
        render.distributions(
            &format!("feature_{}_ridge", i + 1),
            &label,
            &values,
            &groups,
            true,
        )?;
        if let Some((method, points)) = umap
            .as_ref()
            .map(|v| ("UMAP", v))
            .or_else(|| tsne.as_ref().map(|v| ("t-SNE", v)))
            .or_else(|| pca.as_ref().map(|v| ("PCA", v)))
        {
            render.scatter(
                &format!("feature_{}_embedding", i + 1),
                Scatter {
                    title: &format!("{method} expression for {name}"),
                    axes: (&format!("{method} x"), &format!("{method} y")),
                    points,
                    colors: Colors::Value(
                        &values,
                        expression(dataset),
                        config
                            .feature_color_limits
                            .map(|[min, max]| Limits { min, max }),
                    ),
                    correlation: Correlation::None,
                },
            )?;
        }
    }
    let mut genes = selected;
    if let Some(markers) = markers {
        let mut seen: BTreeSet<_> = genes.iter().copied().collect();
        'outer: for rank in 0..config.top_genes {
            for contrast in &markers.contrasts {
                if genes.len() >= config.top_genes {
                    break 'outer;
                }
                if let Some(marker) = contrast.markers.get(rank)
                    && marker.gene < dataset.n_genes()
                    && seen.insert(marker.gene)
                {
                    genes.push(marker.gene);
                }
            }
        }
    }
    genes.truncate(config.top_genes);
    if !genes.is_empty() && !groups.is_empty() {
        render.marker_plots(dataset, &groups, &genes)?;
    }
    if let Some(figure) = render.figure {
        figure.save(out)?;
    }
    Ok(())
}

fn select_features(data: &Dataset, names: &[String]) -> Result<Vec<usize>> {
    let mut selected = Vec::new();
    for name in names {
        let index = if let Some(index) = data
            .genes()
            .iter()
            .position(|gene| gene.id.as_ref() == name)
        {
            index
        } else {
            let mut matches = data
                .genes()
                .iter()
                .enumerate()
                .filter(|(_, gene)| gene.name.as_ref() == name);
            let Some((index, _)) = matches.next() else {
                return Err(Error::invalid(format!("plot gene {name:?} was not found")));
            };
            if matches.next().is_some() {
                return Err(Error::invalid(format!(
                    "ambiguous plot symbol {name:?}; use the feature identifier"
                )));
            }
            index
        };
        if !selected.contains(&index) {
            selected.push(index);
        }
    }
    Ok(selected)
}
