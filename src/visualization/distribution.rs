use super::{
    Canvas, Colors, Correlation, Dataset, Error, Frame, INK, Limits, Moments, QcResult, Renderer,
    Result, Scatter, Theme, blend, expression, feature, number, sample, shorten,
};
use crate::pca::PCAResult;

const BINS: usize = 64;

impl Renderer<'_> {
    pub(super) fn distributions(
        &self,
        stem: &str,
        label: &str,
        values: &[f64],
        groups: &[(u32, Vec<usize>)],
        ridge: bool,
    ) -> Result<()> {
        let mut canvas = Canvas::new(self.config);
        let name = if ridge { "Ridge plot" } else { "Violin plot" };
        canvas.title(18.0, 22.0, &format!("{name} for {label}"));
        let frame = Frame::new(self.config, 24.0);
        let bounds = Limits::new(values.iter().copied());
        let all_group;
        let groups = if groups.is_empty() {
            all_group = vec![(0, (0..values.len()).collect::<Vec<_>>())];
            &all_group
        } else {
            groups
        };
        let density = |cells: &[usize]| {
            let mut bins = [0.0f64; BINS];
            let mut moments = Moments::default();
            for &cell in cells {
                let value = values[cell];
                if value.is_finite() {
                    let position = bounds.unit(value).clamp(0.0, 1.0);
                    moments.push(position);
                    bins[(position * (BINS - 1) as f64).round() as usize] += 1.0;
                }
            }
            // Gaussian smoothing on the fixed plotting grid with Scott's rule.
            let band = ((BINS - 1) as f64
                * moments.sample_variance().unwrap_or_default().sqrt()
                * (moments.count().max(1) as f64).powf(-0.2))
            .clamp(1.0, 12.0);
            std::array::from_fn::<_, BINS, _>(|i| {
                bins.iter()
                    .enumerate()
                    .map(|(j, &n)| {
                        let distance = i.abs_diff(j) as f64 / band;
                        n * (-0.5 * distance * distance).exp()
                    })
                    .sum::<f64>()
            })
        };
        let displayed = (self.config.width as usize / 8).min(groups.len());
        if displayed < groups.len() {
            canvas.text(
                18.0,
                38.0,
                &format!("Showing {displayed} of {} groups", groups.len()),
            );
        }
        let groups = &groups[..displayed];
        let n = groups.len().max(1);
        for (i, (id, cells)) in groups.iter().enumerate() {
            let density = density(cells);
            let max = density.into_iter().fold(0.0f64, f64::max).max(1e-16);
            let base = (i as f64 + 0.5) / n as f64;
            let mut points = Vec::with_capacity(BINS * 2);
            if ridge {
                for (k, value) in density.into_iter().enumerate() {
                    points.push(frame.pos(
                        k as f64 / (BINS - 1) as f64,
                        base + 0.45 * value / max / n as f64,
                    ));
                }
                points.push(frame.pos(1.0, base));
                points.push(frame.pos(0.0, base));
                if i % n.div_ceil(12) == 0 {
                    let (_, y) = frame.pos(0.0, base);
                    canvas.text(6.0, y, &id.to_string());
                }
            } else {
                for side in [1.0, -1.0] {
                    for j in 0..BINS {
                        let k = if side > 0.0 { j } else { BINS - 1 - j };
                        points.push(frame.pos(
                            base + side * 0.40 * density[k] / max / n as f64,
                            k as f64 / (BINS - 1) as f64,
                        ));
                    }
                }
                if i % n.div_ceil(12) == 0 && n > 1 {
                    let (x, y) = frame.pos(base, 0.0);
                    canvas.text(x - 3.0, y + 16.0, &id.to_string());
                }
            }
            canvas.polygon(
                &points,
                super::canvas::tint(self.config.theme.category(*id)),
            );
        }
        frame.axes(
            &mut canvas,
            if ridge {
                label
            } else if n > 1 {
                "Cluster"
            } else {
                ""
            },
            if ridge { "Cluster" } else { label },
        );
        for i in 0..=4 {
            let v = f64::from(i) / 4.0;
            let (x, y) = if ridge {
                frame.pos(v, 0.0)
            } else {
                frame.pos(0.0, v)
            };
            if ridge {
                canvas.text(x - 11.0, y + 18.0, &number(bounds.value(v)));
            } else {
                canvas.text(6.0, y + 3.0, &number(bounds.value(v)));
            }
        }
        self.save(stem, canvas)
    }

    pub(super) fn hvg(&self, data: &QcResult) -> Result<()> {
        let Some(hvg) = &data.hvg else {
            return Ok(());
        };
        let n = data.dataset.n_genes();
        if [
            hvg.means.len(),
            hvg.variances.len(),
            hvg.highly_variable.len(),
            hvg.highly_variable_rank.len(),
        ]
        .into_iter()
        .any(|x| x != n)
        {
            return Err(Error::invalid(
                "HVG plot statistics do not align with the retained features",
            ));
        }
        let points: Vec<_> = hvg
            .means
            .iter()
            .zip(&hvg.variances)
            .map(|(&x, &y)| (f64::from(x), f64::from(y)))
            .collect();
        let ids: Vec<_> = hvg.highly_variable.iter().map(|&x| u32::from(x)).collect();
        let legend = [
            (0, "Other features".to_owned()),
            (1, "Variable features".to_owned()),
        ];
        let mut ranked: Vec<_> = hvg
            .highly_variable_rank
            .iter()
            .enumerate()
            .filter(|(_, r)| **r >= 0)
            .collect();
        ranked.sort_unstable_by_key(|&(_, r)| *r);
        let names: Vec<_> = ranked
            .into_iter()
            .take(self.config.top_genes.min(5))
            .map(|(gene, _)| shorten(&data.dataset.genes()[gene].name, 10))
            .collect();
        let title = if names.is_empty() {
            "Variable features".to_owned()
        } else {
            format!("Variable features   Top: {}", names.join(", "))
        };
        self.scatter(
            "hvg",
            Scatter {
                title: &title,
                axes: ("Mean expression", "Variance"),
                points: &points,
                colors: Colors::Group(&ids, &legend, false),
                correlation: Correlation::None,
            },
        )
    }

    pub(super) fn pca_plots(
        &self,
        data: &Dataset,
        pca: &PCAResult,
        component: usize,
    ) -> Result<()> {
        let dims = pca.explained_variance.len();
        if pca.explained_variance_ratio.len() != dims
            || pca.genes.len().checked_mul(dims) != Some(pca.components.len())
            || pca.genes.iter().any(|&g| g >= data.n_genes())
        {
            return Err(Error::invalid(
                "PCA diagnostics do not align with features and components",
            ));
        }
        let mut sum = 0.0;
        let standard: Vec<_> = pca
            .explained_variance
            .iter()
            .enumerate()
            .map(|(i, &x)| ((i + 1) as f64, f64::from(x).sqrt()))
            .collect();
        let variance: Vec<_> = pca
            .explained_variance
            .iter()
            .enumerate()
            .map(|(i, &x)| ((i + 1) as f64, f64::from(x)))
            .collect();
        let cumulative: Vec<_> = pca
            .explained_variance_ratio
            .iter()
            .enumerate()
            .map(|(i, &x)| {
                sum += f64::from(x);
                ((i + 1) as f64, sum)
            })
            .collect();
        for (stem, label, points) in [
            ("elbow", "Component standard deviation", &standard),
            ("pca_explained_variance", "Explained variance", &variance),
            (
                "pca_cumulative_variance",
                "Cumulative explained fraction",
                &cumulative,
            ),
        ] {
            self.scatter(
                stem,
                Scatter {
                    title: label,
                    axes: ("Component", label),
                    points,
                    colors: Colors::Solid,
                    correlation: Correlation::None,
                },
            )?;
        }
        if self.config.top_genes == 0 || pca.genes.is_empty() || data.n_cells() == 0 {
            return Ok(());
        }
        let loadings =
            &pca.components[component * pca.genes.len()..(component + 1) * pca.genes.len()];
        let cap = self
            .config
            .top_genes
            .min((self.config.height as usize - 104) / 14);
        let mut positive: Vec<_> = (0..loadings.len()).filter(|&i| loadings[i] > 0.0).collect();
        let mut negative: Vec<_> = (0..loadings.len()).filter(|&i| loadings[i] < 0.0).collect();
        positive.sort_unstable_by(|&a, &b| loadings[b].total_cmp(&loadings[a]).then(a.cmp(&b)));
        negative.sort_unstable_by(|&a, &b| loadings[a].total_cmp(&loadings[b]).then(a.cmp(&b)));
        let picks: Vec<_> = positive
            .into_iter()
            .take(cap.div_ceil(2))
            .chain(negative.into_iter().take(cap / 2))
            .collect();
        if picks.is_empty() {
            return Ok(());
        }
        let frame = Frame::new(self.config, 24.0).with_left(130.0);
        let mut canvas = Canvas::new(self.config);
        canvas.title(18.0, 22.0, &format!("PC {} signed loadings", component + 1));
        let max = picks
            .iter()
            .map(|&i| f64::from(loadings[i].abs()))
            .fold(0.0, f64::max);
        let (zero, _) = frame.pos(0.5, 0.0);
        for (row, &i) in picks.iter().enumerate() {
            let loading = f64::from(loadings[i]);
            let (x, y) = frame.pos(
                (loading / max + 1.0) * 0.5,
                1.0 - (row as f64 + 0.5) / picks.len() as f64,
            );
            canvas.rect(
                x.min(zero),
                y - 5.0,
                (x - zero).abs(),
                9.0,
                if loading > 0.0 {
                    self.config.theme.category(0)
                } else {
                    self.config.theme.category(1)
                },
            );
            canvas.text(9.0, y + 4.0, &shorten(&data.genes()[pca.genes[i]].name, 17));
        }
        canvas.line((zero, frame.top), (zero, frame.bottom), INK);
        frame.axes(&mut canvas, "Signed loading", "");
        for i in 0..=4 {
            let unit = f64::from(i) / 4.0;
            let (x, y) = frame.pos(unit, 0.0);
            canvas.text(x - 11.0, y + 18.0, &number(max * (2.0 * unit - 1.0)));
        }
        self.save("pca_loadings", canvas)?;

        let mut cells: Vec<_> = (0..data.n_cells()).collect();
        cells.sort_unstable_by(|&a, &b| {
            pca.scores[a * dims + component]
                .total_cmp(&pca.scores[b * dims + component])
                .then(a.cmp(&b))
        });
        let displayed = (self.config.max_points.min(64)).min(cells.len());
        let tails = displayed.div_ceil(2);
        let cells = [&cells[..tails], &cells[cells.len() - (displayed - tails)..]].concat();
        let genes: Vec<_> = picks.iter().map(|&i| pca.genes[i]).collect();
        let input = Heatmap {
            title: &format!(
                "PC {} expression heatmap   {} extreme cells",
                component + 1,
                displayed
            ),
            data,
            cells: &cells,
            genes: &genes,
            scaled: true,
            labels: &[],
        };
        self.heatmap("pca_heatmap", input)
    }

    pub(super) fn marker_plots(
        &self,
        data: &Dataset,
        grouped: &[(u32, Vec<usize>)],
        genes: &[usize],
    ) -> Result<()> {
        let mut ordered = Vec::with_capacity(data.n_cells());
        for (id, cells) in grouped {
            ordered.extend(cells.iter().map(|&cell| (*id, cell)));
        }
        let samples: Vec<_> = sample(
            ordered.len(),
            self.config.max_points.min(self.config.width as usize - 160),
        )
        .map(|i| ordered[i])
        .collect();
        let (labels, cells): (Vec<_>, Vec<_>) = samples.into_iter().unzip();
        let title = format!(
            "Marker expression heatmap   {} of {} cells",
            cells.len(),
            data.n_cells()
        );
        self.heatmap(
            "marker_heatmap",
            Heatmap {
                title: &title,
                data,
                cells: &cells,
                genes,
                scaled: self.config.scale_marker_heatmap,
                labels: &labels,
            },
        )?;

        let frame = Frame::new(self.config, 30.0).with_left(128.0);
        let mut canvas = Canvas::new(self.config);
        canvas.title(
            18.0,
            22.0,
            "Marker dot plot   Area: detected fraction    Color: group mean",
        );
        canvas.text(18.0, 38.0, expression(data));
        let displayed = ((frame.right - frame.left) / 6.0) as usize;
        let shown = &grouped[..displayed.min(grouped.len())];
        if shown.len() < grouped.len() {
            canvas.text(
                frame.left,
                frame.bottom + 52.0,
                &format!("Showing {} of {} groups", shown.len(), grouped.len()),
            );
        }
        let grouped = shown;
        let mut summaries = Vec::with_capacity(genes.len() * grouped.len());
        for &gene in genes {
            for (_, cells) in grouped {
                let mut detected = 0;
                let mut m = Moments::default();
                for &cell in cells {
                    let v = feature(data, gene, cell);
                    if v.is_finite() {
                        m.push(v);
                        detected += usize::from(v > 0.0);
                    }
                }
                summaries.push((
                    m.mean().unwrap_or_default(),
                    detected as f64 / cells.len() as f64,
                ));
            }
        }
        let limit = Limits::new(summaries.iter().map(|x| x.0));
        let step_x = (frame.right - frame.left) / grouped.len() as f64;
        let step_y = (frame.bottom - frame.top) / genes.len() as f64;
        for (row, &gene) in genes.iter().enumerate() {
            let y = frame.top + (row as f64 + 0.5) * step_y;
            if row % ((13.0 / step_y).ceil() as usize).max(1) == 0 {
                canvas.text(8.0, y + 4.0, &shorten(&data.genes()[gene].name, 16));
            }
            for (col, (id, _)) in grouped.iter().enumerate() {
                let x = frame.left + (col as f64 + 0.5) * step_x;
                let (mean, fraction) = summaries[row * grouped.len() + col];
                if fraction > 0.0 {
                    canvas.point(
                        (x, y),
                        0.45 * step_x.min(step_y).min(25.0) * fraction.sqrt(),
                        self.config.theme.gradient(limit.unit(mean)),
                        1.0,
                    );
                }
                if row == 0 && col % ((28.0 / step_x).ceil() as usize).max(1) == 0 {
                    canvas.color_text(
                        x - 4.0,
                        frame.bottom + 18.0,
                        &id.to_string(),
                        self.config.theme.category(*id),
                    );
                }
            }
        }
        canvas.text(
            frame.left,
            frame.bottom + 37.0,
            &format!(
                "Cluster     Mean {} to {}",
                number(limit.min),
                number(limit.max)
            ),
        );
        self.save("marker_dotplot", canvas)
    }

    fn heatmap(&self, stem: &str, view: Heatmap<'_>) -> Result<()> {
        let mut canvas = Canvas::new(self.config);
        canvas.title(18.0, 22.0, view.title);
        canvas.text(
            18.0,
            38.0,
            if view.scaled && self.config.theme == Theme::Classic {
                "Gene expression Z-score   Orange: -2    White: 0    Blue: +2"
            } else if view.scaled {
                "Gene expression Z-score   -2 to +2"
            } else {
                expression(view.data)
            },
        );
        let frame = Frame::new(self.config, 25.0).with_left(130.0);
        let width = (frame.right - frame.left) / view.cells.len().max(1) as f64;
        let height = (frame.bottom - frame.top) / view.genes.len().max(1) as f64;
        let range = if view.scaled {
            Limits {
                min: -2.0,
                max: 2.0,
            }
        } else {
            Limits::new(view.genes.iter().flat_map(|&gene| {
                (0..view.data.n_cells()).map(move |cell| feature(view.data, gene, cell))
            }))
        };
        for (row, &gene) in view.genes.iter().enumerate() {
            let y = frame.top + row as f64 * height;
            if row % ((12.0 / height).ceil() as usize).max(1) == 0 {
                canvas.text(
                    9.0,
                    y + 0.5 * height + 4.0,
                    &shorten(&view.data.genes()[gene].name, 16),
                );
            }
            let (mean, sd) = if view.scaled {
                let mut m = Moments::default();
                for cell in 0..view.data.n_cells() {
                    let x = feature(view.data, gene, cell);
                    if x.is_finite() {
                        m.push(x);
                    }
                }
                (
                    m.mean().unwrap_or_default(),
                    m.sample_variance().unwrap_or_default().sqrt(),
                )
            } else {
                (0.0, 1.0)
            };
            for (col, &cell) in view.cells.iter().enumerate() {
                let value = if sd > 0.0 {
                    (feature(view.data, gene, cell) - mean) / sd
                } else {
                    0.0
                };
                let t = range.unit(value);
                let color = if !value.is_finite() {
                    self.config.theme.missing()
                } else if view.scaled && self.config.theme != Theme::Monochrome {
                    if t < 0.5 {
                        blend(
                            [255, 255, 255],
                            self.config.theme.category(1),
                            1.0 - 2.0 * t,
                        )
                    } else {
                        blend(
                            [255, 255, 255],
                            self.config.theme.category(0),
                            2.0 * t - 1.0,
                        )
                    }
                } else {
                    self.config.theme.gradient(t)
                };
                canvas.rect(frame.left + col as f64 * width, y, width, height, color);
            }
        }
        for (col, &id) in view.labels.iter().enumerate() {
            canvas.rect(
                frame.left + col as f64 * width,
                frame.bottom + 2.0,
                width,
                6.0,
                self.config.theme.category(id),
            );
            if (col == 0 || view.labels[col - 1] != id) && width >= 1.0 {
                canvas.color_text(
                    frame.left + col as f64 * width,
                    frame.bottom + 22.0,
                    &id.to_string(),
                    self.config.theme.category(id),
                );
            }
        }
        if !view.scaled {
            canvas.text(
                10.0,
                frame.bottom + 40.0,
                &format!("Color range {} to {}", number(range.min), number(range.max)),
            );
        }
        self.save(stem, canvas)
    }
}

struct Heatmap<'a> {
    title: &'a str,
    data: &'a Dataset,
    cells: &'a [usize],
    genes: &'a [usize],
    scaled: bool,
    labels: &'a [u32],
}
