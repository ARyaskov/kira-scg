use std::{
    fmt::Write as _,
    io::{BufWriter, Write},
};

use flate2::{Compression, write::ZlibEncoder};

use super::canvas::Color;

pub(super) struct Pdf {
    pub content: String,
    height: f64,
}

impl Pdf {
    pub fn new(height: u32) -> Self {
        Self {
            content: String::new(),
            height: f64::from(height),
        }
    }

    fn paint(&mut self, [r, g, b]: Color, operator: &str) {
        let [r, g, b] = [r, g, b].map(|v| f64::from(v) / 255.0);
        let _ = writeln!(self.content, "{r:.5} {g:.5} {b:.5} {operator}");
    }

    pub fn text(&mut self, x: f64, y: f64, label: &str, color: Color, size: f64, bold: bool) {
        self.paint(color, "rg");
        let y = self.height - y;
        let font = if bold { "F2" } else { "F1" };
        let _ = write!(self.content, "BT /{font} {size:.2} Tf {x:.2} {y:.2} Td (");
        for ch in label.chars() {
            let byte = win_ansi(ch);
            match byte {
                b'(' | b')' | b'\\' => {
                    let _ = write!(self.content, "\\{}", char::from(byte));
                }
                32..=126 => self.content.push(char::from(byte)),
                _ => {
                    let _ = write!(self.content, "\\{byte:03o}");
                }
            }
        }
        self.content.push_str(") Tj ET\n");
    }

    pub fn line(&mut self, (x1, y1): (f64, f64), (x2, y2): (f64, f64), color: Color) {
        self.paint(color, "RG");
        let (y1, y2) = (self.height - y1, self.height - y2);
        let _ = writeln!(self.content, "{x1:.2} {y1:.2} m {x2:.2} {y2:.2} l S");
    }

    pub fn rect(&mut self, x: f64, y: f64, width: f64, height: f64, color: Color) {
        self.paint(color, "rg");
        let y = self.height - y - height;
        let _ = writeln!(self.content, "{x:.2} {y:.2} {width:.2} {height:.2} re f");
    }

    pub fn point(&mut self, (x, y): (f64, f64), radius: f64, color: Color, transparent: bool) {
        if transparent {
            self.content.push_str("q /Alpha gs\n");
        }
        self.paint(color, "rg");
        let y = self.height - y;
        let k = radius * 0.552_284_749_8;
        let _ = writeln!(self.content, "{:.2} {y:.2} m", x + radius);
        let curves = [
            [(radius, k), (k, radius), (0.0, radius)],
            [(-k, radius), (-radius, k), (-radius, 0.0)],
            [(-radius, -k), (-k, -radius), (0.0, -radius)],
            [(k, -radius), (radius, -k), (radius, 0.0)],
        ];
        for [(a, b), (c, d), (e, f)] in curves {
            let _ = writeln!(
                self.content,
                "{:.2} {:.2} {:.2} {:.2} {:.2} {:.2} c",
                x + a,
                y + b,
                x + c,
                y + d,
                x + e,
                y + f
            );
        }
        self.content.push_str("h f\n");
        if transparent {
            self.content.push_str("Q\n");
        }
    }

    pub fn polygon(&mut self, vertices: &[(f64, f64)], color: Color) {
        let Some((&(x, y), rest)) = vertices.split_first() else {
            return;
        };
        self.paint(color, "rg");
        let _ = writeln!(self.content, "{x:.2} {:.2} m", self.height - y);
        for &(x, y) in rest {
            let _ = writeln!(self.content, "{x:.2} {:.2} l", self.height - y);
        }
        self.content.push_str("h f*\n");
    }

    pub fn panel(&mut self, child: &Self, x: u32, y: u32, width: u32, height: u32) {
        let y = self.height - f64::from(y + height);
        let _ = writeln!(
            self.content,
            "q 1 0 0 1 {x} {y:.2} cm 0 0 {width} {height} re W n"
        );
        self.content.push_str(&child.content);
        self.content.push_str("Q\n");
    }

    pub fn write(
        &self,
        file: &mut BufWriter<std::fs::File>,
        width: u32,
        height: u32,
        opacity: f64,
    ) -> std::io::Result<()> {
        let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(self.content.as_bytes())?;
        let stream = encoder.finish()?;
        let objects = [
            "<< /Type /Catalog /Pages 2 0 R >>".to_owned(),
            "<< /Type /Pages /Kids [3 0 R] /Count 1 >>".to_owned(),
            format!(
                "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {width} {height}] /Resources \
                 << /Font << /F1 4 0 R /F2 5 0 R >> /ExtGState << /Alpha 6 0 R >> >> /Contents 7 0 R >>"
            ),
            "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
                .to_owned(),
            "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
                .to_owned(),
            format!("<< /Type /ExtGState /ca {opacity:.5} >>"),
            format!("<< /Length {} /Filter /FlateDecode >>", stream.len()),
        ];
        let header = b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n";
        file.write_all(header)?;
        let mut offset = header.len();
        let mut offsets = [0; 7];
        for (i, object) in objects.iter().enumerate() {
            offsets[i] = offset;
            let start = format!("{} 0 obj\n{object}\n", i + 1);
            let end = b"endobj\n";
            file.write_all(start.as_bytes())?;
            offset += start.len() + end.len();
            if i == objects.len() - 1 {
                file.write_all(b"stream\n")?;
                file.write_all(&stream)?;
                file.write_all(b"\nendstream\n")?;
                offset += b"stream\n\nendstream\n".len() + stream.len();
            }
            file.write_all(end)?;
        }
        writeln!(file, "xref\n0 8\n0000000000 65535 f ")?;
        for position in offsets {
            writeln!(file, "{position:010} 00000 n ")?;
        }
        writeln!(
            file,
            "trailer\n<< /Size 8 /Root 1 0 R >>\nstartxref\n{offset}\n%%EOF"
        )
    }
}

fn win_ansi(ch: char) -> u8 {
    const EXTRA: [char; 32] = [
        '€', '\0', '‚', 'ƒ', '„', '…', '†', '‡', 'ˆ', '‰', 'Š', '‹', 'Œ', '\0', 'Ž', '\0', '\0',
        '‘', '’', '“', '”', '•', '–', '—', '˜', '™', 'š', '›', 'œ', '\0', 'ž', 'Ÿ',
    ];
    match ch {
        ' '..='~' | '\u{a0}'..='\u{ff}' => ch as u8,
        ch if ch.is_control() => b' ',
        _ => EXTRA
            .iter()
            .position(|&candidate| candidate == ch)
            .map_or(b'?', |index| 128 + index as u8),
    }
}
