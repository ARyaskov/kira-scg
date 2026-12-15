use std::{cell::RefCell, path::Path};

use serde::{Deserialize, Serialize};

use super::{Canvas, Error, PlotConfig, Result, shorten};

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(default, deny_unknown_fields)]
pub struct FigureLayout {
    pub columns: u32,
    pub gap: u32,
    pub title: Option<String>,
    pub panels: Vec<FigurePanel>,
    pub align_axes: bool,
}

impl Default for FigureLayout {
    fn default() -> Self {
        Self {
            columns: 2,
            gap: 16,
            title: None,
            panels: Vec::new(),
            align_axes: true,
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FigurePanel {
    pub plot: String,
    pub label: Option<String>,
}

impl FigureLayout {
    fn size(&self, config: &PlotConfig) -> Result<(u32, u32)> {
        let n = self.panels.len();
        if !(1..=16).contains(&n)
            || !(1..=n as u32).contains(&self.columns)
            || self.gap > 128
            || self.panels.iter().any(|p| p.plot.is_empty())
            || (self.align_axes && config.width < 480)
        {
            return Err(Error::invalid(
                "plot layout needs 1 to 16 named panels, at most one column per panel, a gap up to 128, and at least 480 width for aligned axes",
            ));
        }
        let rows = (n as u32).div_ceil(self.columns);
        let width = self.columns * config.width + (self.columns + 1) * self.gap;
        let height = self.title_height()
            + rows * (config.height + self.label_height())
            + (rows + 1) * self.gap;
        if width > 4096 || height > 4096 {
            return Err(Error::invalid(
                "plot layout exceeds 4096 units on either side",
            ));
        }
        Ok((width, height))
    }

    fn label_height(&self) -> u32 {
        if self.panels.iter().any(|p| p.label.is_some()) {
            24
        } else {
            0
        }
    }

    fn title_height(&self) -> u32 {
        if self.title.is_some() { 30 } else { 0 }
    }
}

pub(super) struct Figure<'a> {
    canvas: RefCell<Canvas>,
    layout: &'a FigureLayout,
    config: &'a PlotConfig,
    drawn: RefCell<Vec<bool>>,
}

impl<'a> Figure<'a> {
    pub fn new(layout: &'a FigureLayout, config: &'a PlotConfig) -> Result<Self> {
        let (width, height) = layout.size(config)?;
        let mut canvas = Canvas::sized(config, width, height);
        if let Some(title) = &layout.title {
            canvas.heading(
                f64::from(layout.gap + 10),
                23.0,
                &shorten(
                    title,
                    (width.saturating_sub(2 * layout.gap + 20) / 15) as usize,
                ),
            );
        }
        Ok(Self {
            canvas: RefCell::new(canvas),
            layout,
            config,
            drawn: RefCell::new(vec![false; layout.panels.len()]),
        })
    }

    pub fn add(&self, stem: &str, panel: &Canvas) {
        for (i, spec) in self.layout.panels.iter().enumerate() {
            if spec.plot != stem {
                continue;
            }
            let layout = self.layout;
            let col = i as u32 % layout.columns;
            let row = i as u32 / layout.columns;
            let left = layout.gap + col * (self.config.width + layout.gap);
            let top = layout.title_height()
                + layout.gap
                + row * (self.config.height + layout.label_height() + layout.gap);
            let mut canvas = self.canvas.borrow_mut();
            if let Some(label) = &spec.label {
                canvas.heading(
                    f64::from(left + 10),
                    f64::from(top + 17),
                    &shorten(label, ((self.config.width - 20) / 15) as usize),
                );
            }
            canvas.panel(panel, left, top + layout.label_height());
            self.drawn.borrow_mut()[i] = true;
        }
    }

    pub fn save(self, directory: &Path) -> Result<()> {
        for (panel, drawn) in self.layout.panels.iter().zip(self.drawn.into_inner()) {
            if !drawn {
                return Err(Error::invalid(format!(
                    "plot layout panel {:?} is unavailable for these inputs",
                    panel.plot
                )));
            }
        }
        self.canvas.into_inner().save(directory, "publication")
    }
}
