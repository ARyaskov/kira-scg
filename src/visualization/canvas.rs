use std::{
    fmt::Write as _,
    io::{BufWriter, Write},
    path::Path,
};

use flate2::{Compression, write::ZlibEncoder};

use crate::{Error, Result};

use super::{PlotConfig, Theme, pdf::Pdf};

pub(super) type Color = [u8; 3];
pub(super) const INK: Color = [40, 46, 55];
const PAPER: Color = [255, 255, 255];

pub(super) struct Canvas {
    width: u32,
    height: u32,
    svg: Option<String>,
    pixels: Option<Vec<u8>>,
    pdf: Option<Pdf>,
    opacity: f64,
    theme: Theme,
}

impl Canvas {
    pub fn new(config: &PlotConfig) -> Self {
        Self::sized(config, config.width, config.height)
    }

    pub fn sized(config: &PlotConfig, width: u32, height: u32) -> Self {
        Self {
            width,
            height,
            svg: config.svg.then(String::new),
            pixels: config
                .png
                .then(|| vec![255; width as usize * height as usize * 3]),
            pdf: config.pdf.then(|| Pdf::new(height)),
            opacity: config.opacity,
            theme: config.theme,
        }
    }

    pub fn color_text(&mut self, x: f64, y: f64, label: &str, color: Color) {
        self.draw_text((x, y), label, color, 12.0, false);
    }

    pub fn heading(&mut self, x: f64, y: f64, label: &str) {
        self.draw_text((x, y), label, INK, 15.0, true);
    }

    pub fn title(&mut self, x: f64, y: f64, label: &str) {
        if self.theme == Theme::Classic {
            self.text(x, y, label);
        } else {
            self.heading(x, y, label);
        }
    }

    fn draw_text(&mut self, (x, y): (f64, f64), label: &str, color: Color, size: f64, bold: bool) {
        if let Some(pdf) = &mut self.pdf {
            pdf.text(x, y, label, color, size, bold);
        }
        if let Some(svg) = &mut self.svg {
            let mut escaped = String::with_capacity(label.len());
            for ch in label.chars() {
                match ch {
                    '&' => escaped.push_str("&amp;"),
                    '<' => escaped.push_str("&lt;"),
                    '>' => escaped.push_str("&gt;"),
                    c if c.is_control() || matches!(c, '\u{fffe}' | '\u{ffff}') => {
                        escaped.push(' ')
                    }
                    c => escaped.push(c),
                }
            }
            let [r, g, b] = color;
            let weight = if bold { " font-weight=\"bold\"" } else { "" };
            let _ = writeln!(
                svg,
                "<text x=\"{x:.2}\" y=\"{y:.2}\" fill=\"#{r:02x}{g:02x}{b:02x}\" font-family=\"sans-serif\" font-size=\"{size}\"{weight}>{escaped}</text>"
            );
        }
        if self.pixels.is_none() {
            return;
        }
        let x = x.round() as i32;
        let y = y.round() as i32 - 8;
        for (index, ch) in label.chars().take(self.width as usize / 6).enumerate() {
            for (row, bits) in glyph(ch).into_iter().enumerate() {
                for col in 0..5 {
                    if bits & (1 << (4 - col)) != 0 {
                        self.pixel(x + index as i32 * 6 + col, y + row as i32, color, 1.0);
                    }
                }
            }
        }
    }

    pub fn text(&mut self, x: f64, y: f64, label: &str) {
        self.color_text(x, y, label, INK);
    }

    pub fn line(&mut self, a: (f64, f64), b: (f64, f64), color: Color) {
        if let Some(pdf) = &mut self.pdf {
            pdf.line(a, b, color);
        }
        let ((x1, y1), (x2, y2)) = (a, b);
        if let Some(svg) = &mut self.svg {
            let [r, g, b] = color;
            let _ = writeln!(
                svg,
                "<line x1=\"{x1:.2}\" y1=\"{y1:.2}\" x2=\"{x2:.2}\" y2=\"{y2:.2}\" stroke=\"#{r:02x}{g:02x}{b:02x}\"/>"
            );
        }
        if self.pixels.is_none() {
            return;
        }
        let steps = (x2 - x1).abs().max((y2 - y1).abs()).ceil() as u32;
        for step in 0..=steps {
            let t = step as f64 / steps.max(1) as f64;
            self.pixel(
                (x1 + (x2 - x1) * t).round() as i32,
                (y1 + (y2 - y1) * t).round() as i32,
                color,
                1.0,
            );
        }
    }

    pub fn rect(&mut self, x: f64, y: f64, width: f64, height: f64, color: Color) {
        if let Some(pdf) = &mut self.pdf {
            pdf.rect(x, y, width, height, color);
        }
        if let Some(svg) = &mut self.svg {
            let [r, g, b] = color;
            let _ = writeln!(
                svg,
                "<rect x=\"{x:.2}\" y=\"{y:.2}\" width=\"{width:.2}\" height=\"{height:.2}\" fill=\"#{r:02x}{g:02x}{b:02x}\"/>"
            );
        }
        if self.pixels.is_none() {
            return;
        }
        for row in (y.round() as i32).max(0)..((y + height).ceil() as i32).min(self.height as i32) {
            for col in (x.round() as i32).max(0)..((x + width).ceil() as i32).min(self.width as i32)
            {
                self.pixel(col, row, color, 1.0);
            }
        }
    }

    pub fn point(&mut self, pos: (f64, f64), radius: f64, color: Color, opacity: f64) {
        if let Some(pdf) = &mut self.pdf {
            pdf.point(pos, radius, color, opacity < 1.0);
        }
        let (x, y) = pos;
        if let Some(svg) = &mut self.svg {
            let [r, g, b] = color;
            let _ = writeln!(
                svg,
                "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"{radius:.2}\" fill=\"#{r:02x}{g:02x}{b:02x}\" fill-opacity=\"{opacity:.3}\"/>"
            );
        }
        if self.pixels.is_none() {
            return;
        }
        for row in ((y - radius).floor() as i32).max(0)
            ..=((y + radius).ceil() as i32).min(self.height as i32 - 1)
        {
            for col in ((x - radius).floor() as i32).max(0)
                ..=((x + radius).ceil() as i32).min(self.width as i32 - 1)
            {
                if (f64::from(col) - x).hypot(f64::from(row) - y) <= radius {
                    self.pixel(col, row, color, opacity);
                }
            }
        }
    }

    pub fn polygon(&mut self, vertices: &[(f64, f64)], color: Color) {
        if let Some(pdf) = &mut self.pdf {
            pdf.polygon(vertices, color);
        }
        if let Some(svg) = &mut self.svg {
            let [r, g, b] = color;
            let _ = write!(svg, "<polygon fill=\"#{r:02x}{g:02x}{b:02x}\" points=\"");
            for &(x, y) in vertices {
                let _ = write!(svg, "{x:.2},{y:.2} ");
            }
            let _ = writeln!(svg, "\"/>");
        }
        if self.pixels.is_none() {
            return;
        }
        let mut intersections = Vec::with_capacity(vertices.len());
        let (min, max) = vertices
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), &(_, y)| {
                (min.min(y), max.max(y))
            });
        for row in (min.floor() as i32).max(0)..=((max.ceil() as i32).min(self.height as i32 - 1)) {
            let y = f64::from(row) + 0.5;
            intersections.clear();
            for ((x0, y0), (x1, y1)) in vertices
                .iter()
                .copied()
                .zip(vertices.iter().copied().cycle().skip(1))
            {
                if (y0 <= y && y < y1) || (y1 <= y && y < y0) {
                    intersections.push(x0 + (x1 - x0) * (y - y0) / (y1 - y0));
                }
            }
            intersections.sort_unstable_by(f64::total_cmp);
            for pair in intersections.as_chunks::<2>().0 {
                for col in (pair[0].ceil() as i32).max(0)
                    ..=(pair[1].floor() as i32).min(self.width as i32 - 1)
                {
                    self.pixel(col, row, color, 1.0);
                }
            }
        }
    }

    fn pixel(&mut self, x: i32, y: i32, color: Color, opacity: f64) {
        if x < 0 || y < 0 || x as u32 >= self.width || y as u32 >= self.height {
            return;
        }
        if let Some(pixels) = &mut self.pixels {
            let start = (y as usize * self.width as usize + x as usize) * 3;
            for (out, value) in pixels[start..start + 3].iter_mut().zip(color) {
                *out =
                    (f64::from(*out) * (1.0 - opacity) + f64::from(value) * opacity).round() as u8;
            }
        }
    }

    pub fn panel(&mut self, child: &Self, x: u32, y: u32) {
        let Self { width, height, .. } = *child;
        if let (Some(svg), Some(markup)) = (&mut self.svg, &child.svg) {
            let _ = writeln!(
                svg,
                "<svg x=\"{x}\" y=\"{y}\" width=\"{width}\" height=\"{height}\" overflow=\"hidden\">"
            );
            svg.push_str(markup);
            svg.push_str("</svg>\n");
        }
        if let (Some(pdf), Some(content)) = (&mut self.pdf, &child.pdf) {
            pdf.panel(content, x, y, width, height);
        }
        if let (Some(pixels), Some(source)) = (&mut self.pixels, &child.pixels) {
            let row_width = width as usize * 3;
            for (i, row) in source.chunks_exact(row_width).enumerate() {
                let start = ((y as usize + i) * self.width as usize + x as usize) * 3;
                pixels[start..start + row_width].copy_from_slice(row);
            }
        }
    }

    pub fn save(self, directory: &Path, stem: &str) -> Result<()> {
        if let Some(svg) = self.svg {
            let path = directory.join(format!("{stem}.svg"));
            let (width, height) = (self.width, self.height);
            write_atomic(&path, |file| {
                writeln!(
                    file,
                    r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img"><rect width="100%" height="100%" fill="white"/>"#
                )?;
                file.write_all(svg.as_bytes())?;
                file.write_all(b"</svg>\n")
            })?;
        }
        if let Some(pdf) = self.pdf {
            let path = directory.join(format!("{stem}.pdf"));
            write_atomic(&path, |file| {
                pdf.write(file, self.width, self.height, self.opacity)
            })?;
        }
        if let Some(pixels) = self.pixels {
            let path = directory.join(format!("{stem}.png"));
            let mut header = [0u8; 13];
            header[..4].copy_from_slice(&self.width.to_be_bytes());
            header[4..8].copy_from_slice(&self.height.to_be_bytes());
            header[8] = 8;
            header[9] = 2;
            write_atomic(&path, |file| {
                file.write_all(b"\x89PNG\r\n\x1a\n")?;
                png_chunk(file, b"IHDR", &header)?;
                let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
                for row in pixels.chunks_exact(self.width as usize * 3) {
                    encoder.write_all(&[0])?;
                    encoder.write_all(row)?;
                }
                png_chunk(file, b"IDAT", &encoder.finish()?)?;
                png_chunk(file, b"IEND", &[])
            })?;
        }
        Ok(())
    }
}

fn write_atomic(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<std::fs::File>) -> std::io::Result<()>,
) -> Result<()> {
    let temp = path.with_extension(format!(
        "{}.{}.tmp",
        path.extension().and_then(|s| s.to_str()).unwrap_or("plot"),
        std::process::id()
    ));
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&temp)
        .map_err(|e| Error::io(&temp, e))?;
    let mut output = BufWriter::new(file);
    let result = write(&mut output).and_then(|()| output.flush());
    drop(output);
    if let Err(e) = result.and_then(|()| std::fs::rename(&temp, path)) {
        let _ = std::fs::remove_file(&temp);
        return Err(Error::io(path, e));
    }
    Ok(())
}

fn png_chunk(file: &mut impl Write, kind: &[u8; 4], data: &[u8]) -> std::io::Result<()> {
    let length = u32::try_from(data.len()).map_err(std::io::Error::other)?;
    file.write_all(&length.to_be_bytes())?;
    file.write_all(kind)?;
    file.write_all(data)?;
    let crc = kind.iter().chain(data).fold(u32::MAX, |acc, byte| {
        let mut crc = acc ^ u32::from(*byte);
        for _ in 0..8 {
            crc = if crc & 1 == 0 {
                crc >> 1
            } else {
                (crc >> 1) ^ 0xedb8_8320
            };
        }
        crc
    });
    file.write_all(&(!crc).to_be_bytes())
}

pub(super) fn blend(a: Color, b: Color, fraction: f64) -> Color {
    let fraction = fraction.clamp(0.0, 1.0);
    std::array::from_fn(|i| {
        (f64::from(a[i]) * (1.0 - fraction) + f64::from(b[i]) * fraction).round() as u8
    })
}
pub(super) fn tint(color: Color) -> Color {
    blend(PAPER, color, 0.55)
}

// Bitmap glyphs for headless PNG axis labels.
fn glyph(ch: char) -> [u8; 7] {
    match ch.to_ascii_uppercase() {
        'A' => [14, 17, 17, 31, 17, 17, 17],
        'B' => [30, 17, 17, 30, 17, 17, 30],
        'C' => [14, 17, 16, 16, 16, 17, 14],
        'D' => [30, 17, 17, 17, 17, 17, 30],
        'E' => [31, 16, 16, 30, 16, 16, 31],
        'F' => [31, 16, 16, 30, 16, 16, 16],
        'G' => [14, 17, 16, 23, 17, 17, 15],
        'H' => [17, 17, 17, 31, 17, 17, 17],
        'I' => [31, 4, 4, 4, 4, 4, 31],
        'J' => [7, 2, 2, 2, 18, 18, 12],
        'K' => [17, 18, 20, 24, 20, 18, 17],
        'L' => [16, 16, 16, 16, 16, 16, 31],
        'M' => [17, 27, 21, 17, 17, 17, 17],
        'N' => [17, 25, 21, 19, 17, 17, 17],
        'O' => [14, 17, 17, 17, 17, 17, 14],
        'P' => [30, 17, 17, 30, 16, 16, 16],
        'Q' => [14, 17, 17, 17, 21, 18, 13],
        'R' => [30, 17, 17, 30, 20, 18, 17],
        'S' => [15, 16, 16, 14, 1, 1, 30],
        'T' => [31, 4, 4, 4, 4, 4, 4],
        'U' => [17, 17, 17, 17, 17, 17, 14],
        'V' => [17, 17, 17, 17, 17, 10, 4],
        'W' => [17, 17, 17, 17, 21, 27, 17],
        'X' => [17, 17, 10, 4, 10, 17, 17],
        'Y' => [17, 17, 10, 4, 4, 4, 4],
        'Z' => [31, 1, 2, 4, 8, 16, 31],
        '0' => [14, 17, 19, 21, 25, 17, 14],
        '1' => [4, 12, 4, 4, 4, 4, 14],
        '2' => [14, 17, 1, 2, 4, 8, 31],
        '3' => [30, 1, 1, 14, 1, 1, 30],
        '4' => [2, 6, 10, 18, 31, 2, 2],
        '5' => [31, 16, 16, 30, 1, 1, 30],
        '6' => [6, 8, 16, 30, 17, 17, 14],
        '7' => [31, 1, 2, 4, 8, 8, 8],
        '8' => [14, 17, 17, 14, 17, 17, 14],
        '9' => [14, 17, 17, 15, 1, 2, 12],
        '-' => [0, 0, 0, 31, 0, 0, 0],
        '_' => [0, 0, 0, 0, 0, 0, 31],
        '.' => [0, 0, 0, 0, 0, 0, 4],
        ':' => [0, 0, 4, 0, 4, 0, 0],
        ',' => [0, 0, 0, 0, 0, 4, 8],
        '/' => [1, 1, 2, 4, 8, 16, 16],
        '(' => [2, 4, 8, 8, 8, 4, 2],
        ')' => [8, 4, 2, 2, 2, 4, 8],
        '=' => [0, 0, 31, 0, 31, 0, 0],
        ' ' => [0; 7],
        _ => [14, 17, 1, 2, 4, 0, 4],
    }
}
