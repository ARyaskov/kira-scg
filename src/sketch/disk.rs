use std::{
    collections::HashSet,
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

use flate2::read::MultiGzDecoder;

use crate::types::{Gene, RNA_FEATURE_TYPE};
use crate::{Error, Result, output};

const MAGIC: &[u8; 8] = b"KSCGMX01";
const ENTRY_BYTES: u64 = 12;
const HEADER_BYTES: u64 = 32;

fn open(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    if path.extension().is_some_and(|s| s == "gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

struct Mex {
    path: PathBuf,
    reader: Box<dyn BufRead>,
    genes: usize,
    cells: usize,
    entries: u64,
}

impl Mex {
    fn open(path: &Path, coerce: bool) -> Result<Self> {
        let mut reader = open(path)?;
        let mut line = String::new();
        let mut next = |line: &mut String| {
            line.clear();
            reader.read_line(line).map_err(|e| Error::io(path, e))
        };
        next(&mut line)?;
        let banner = line.to_ascii_lowercase();
        let parts = banner.split_whitespace().collect::<Vec<_>>();
        let int_banner = matches!(
            parts.as_slice(),
            [
                "%%matrixmarket",
                "matrix",
                "coordinate",
                "integer",
                "general"
            ]
        );
        let coerced_real_banner = coerce
            && matches!(
                parts.as_slice(),
                ["%%matrixmarket", "matrix", "coordinate", "real", "general"]
            );
        if !(int_banner || coerced_real_banner) {
            return Err(Error::mtx(
                path,
                "expected general coordinate integer counts, or a real banner with --coerce-integral-counts",
            ));
        }
        loop {
            if next(&mut line)? == 0 {
                return Err(Error::mtx(path, "missing matrix dimensions"));
            }
            if !line.trim().is_empty() && !line.trim_start().starts_with('%') {
                break;
            }
        }
        let dims = line
            .split_whitespace()
            .map(str::parse::<u64>)
            .collect::<std::result::Result<Vec<_>, _>>();
        let Ok(dims) = dims else {
            return Err(Error::mtx(path, "invalid matrix dimensions"));
        };
        let [genes, cells, entries] = dims[..] else {
            return Err(Error::mtx(path, "invalid matrix dimensions"));
        };
        if genes == 0 || genes > u64::from(u32::MAX) || cells == 0 || cells > u64::from(u32::MAX) {
            return Err(Error::mtx(path, "unsupported matrix dimensions"));
        }
        Ok(Self {
            path: path.into(),
            reader,
            genes: genes as usize,
            cells: cells as usize,
            entries,
        })
    }

    fn visit(mut self, mut f: impl FnMut(u32, usize, u64) -> Result<()>) -> Result<()> {
        let mut line = String::new();
        let mut seen = 0;
        loop {
            line.clear();
            if self
                .reader
                .read_line(&mut line)
                .map_err(|e| Error::io(&self.path, e))?
                == 0
            {
                break;
            }
            let line = line.trim();
            if line.is_empty() || line.starts_with('%') {
                continue;
            }
            let mut words = line.split_whitespace();
            let row = words.next().and_then(|x| x.parse::<u32>().ok());
            let cell = words.next().and_then(|x| x.parse::<usize>().ok());
            let value = words.next().and_then(|x| x.parse::<u64>().ok());
            if let (Some(row), Some(cell), Some(value), None) = (row, cell, value, words.next())
                && (1..=self.genes).contains(&(row as usize))
                && (1..=self.cells).contains(&cell)
                && seen < self.entries
            {
                f(row - 1, cell - 1, value)?;
                seen += 1;
            } else {
                return Err(Error::mtx(
                    &self.path,
                    format!("invalid integer coordinate record {}", seen + 1),
                ));
            }
        }
        if seen != self.entries {
            return Err(Error::mtx(
                &self.path,
                "coordinate record count differs from header",
            ));
        }
        Ok(())
    }
}

fn file_length(cells: usize, entries: u64) -> Result<u64> {
    entries
        .checked_mul(ENTRY_BYTES)
        .and_then(|x| x.checked_add(HEADER_BYTES + 8 * cells as u64))
        .ok_or_else(|| Error::invalid("disk index size overflows"))
}

fn validated_axis(
    path: &Path,
    out: &Path,
    size: usize,
    features: bool,
    budget: usize,
) -> Result<()> {
    let mut seen = HashSet::new();
    let mut occupied = 0usize;
    let mut writer = BufWriter::new(File::create(out).map_err(|e| Error::io(out, e))?);
    for line in open(path)?.lines() {
        let line = line.map_err(|e| Error::io(path, e))?;
        let line = line.trim_end_matches(['\r', '\n']);
        let id = if features {
            line.split('\t').next().unwrap_or_default().trim()
        } else {
            line.trim()
        };
        occupied = occupied.saturating_add(id.len() + 96);
        if occupied > budget || seen.len() >= size {
            return Err(Error::invalid(
                "invalid axis length or axis validation exceeds memory budget",
            ));
        }
        if id.is_empty() || id.contains('\t') || !seen.insert(id.to_owned()) {
            return Err(Error::tsv(path, "empty or duplicate axis identifier"));
        }
        if features {
            let mut fields = line.split('\t').skip(1).map(str::trim);
            let name = fields.next().filter(|x| !x.is_empty()).unwrap_or(id);
            let kind = fields
                .next()
                .filter(|x| !x.is_empty())
                .unwrap_or(RNA_FEATURE_TYPE);
            writeln!(writer, "{id}\t{name}\t{kind}").map_err(|e| Error::io(out, e))?;
        } else {
            writeln!(writer, "{id}").map_err(|e| Error::io(out, e))?;
        }
    }
    if seen.len() != size {
        return Err(Error::tsv(
            path,
            "axis length differs from matrix dimensions",
        ));
    }
    writer.flush().map_err(|e| Error::io(out, e))
}

/// Convert a 10x MEX input into a reusable, cell-major disk index.
pub fn index(input: &Path, out: &Path, coerce: bool, budget: usize) -> Result<()> {
    let paths = kira_scio::discover(input).map_err(|e| Error::scio(input, e))?;
    let features = paths
        .features
        .or(paths.genes)
        .ok_or_else(|| Error::invalid("missing features.tsv or genes.tsv"))?;
    let barcodes = paths
        .barcodes
        .ok_or_else(|| Error::invalid("missing barcodes.tsv"))?;
    let matrix = paths.matrix;
    let source = Mex::open(&matrix, coerce)?;
    let (genes, cells, entries) = (source.genes, source.cells, source.entries);
    let expected_len = file_length(cells, entries)?;
    if cells.saturating_mul(16) > budget {
        return Err(Error::invalid("disk index workspace exceeds memory budget"));
    }
    if out.exists() {
        return Err(Error::invalid("disk index destination must not exist"));
    }
    output::write_atomic(out, |stage| {
        fs::create_dir(stage).map_err(|e| Error::io(stage, e))?;
        validated_axis(&features, &stage.join("features.tsv"), genes, true, budget)?;
        validated_axis(&barcodes, &stage.join("barcodes.tsv"), cells, false, budget)?;
        let mut sizes = vec![0u64; cells];
        source.visit(|_, cell, _| {
            sizes[cell] += 1;
            Ok(())
        })?;
        let path = stage.join("matrix.bin");
        let data = File::create(&path).map_err(|e| Error::io(&path, e))?;
        data.set_len(expected_len)
            .map_err(|e| Error::io(&path, e))?;
        let mut writer = BufWriter::new(data);
        writer.write_all(MAGIC).map_err(|e| Error::io(&path, e))?;
        for value in [genes as u64, cells as u64, entries] {
            writer
                .write_all(&value.to_le_bytes())
                .map_err(|e| Error::io(&path, e))?;
        }
        let mut ends = Vec::with_capacity(cells);
        let mut next = HEADER_BYTES + 8 * cells as u64;
        for size in &mut sizes {
            writer
                .write_all(&size.to_le_bytes())
                .map_err(|e| Error::io(&path, e))?;
            let start = next;
            next += *size * ENTRY_BYTES;
            *size = start;
            ends.push(next);
        }
        let mut position = HEADER_BYTES + 8 * cells as u64;
        let source = Mex::open(&matrix, coerce)?;
        if (source.genes, source.cells, source.entries) != (genes, cells, entries) {
            return Err(Error::mtx(&matrix, "matrix header changed while indexing"));
        }
        source.visit(|gene, cell, value| {
            let target = sizes[cell];
            if target >= ends[cell] {
                return Err(Error::mtx(
                    &matrix,
                    "matrix column sizes changed while indexing",
                ));
            }
            if position != target {
                writer
                    .seek(SeekFrom::Start(target))
                    .map_err(|e| Error::io(&path, e))?;
            }
            let mut record = [0; ENTRY_BYTES as usize];
            record[..4].copy_from_slice(&gene.to_le_bytes());
            record[4..].copy_from_slice(&value.to_le_bytes());
            writer.write_all(&record).map_err(|e| Error::io(&path, e))?;
            position = target + ENTRY_BYTES;
            sizes[cell] = position;
            Ok(())
        })?;
        writer.flush().map_err(|e| Error::io(&path, e))?;
        drop((ends, sizes));
        let index = DiskMatrix::open(stage, budget)?;
        index.visit(|_, _, _| Ok(()))
    })
}

fn read_u64(reader: &mut impl Read, path: &Path) -> Result<u64> {
    let mut bytes = [0; 8];
    reader
        .read_exact(&mut bytes)
        .map_err(|e| Error::io(path, e))?;
    Ok(u64::from_le_bytes(bytes))
}

/// Cell-major sparse integer matrix with sequential scans and a single column buffer.
pub struct DiskMatrix {
    directory: PathBuf,
    pub genes: Vec<Gene>,
    pub cells: usize,
    entries: u64,
    budget: usize,
}

impl DiskMatrix {
    pub fn open(path: &Path, budget: usize) -> Result<Self> {
        let matrix = path.join("matrix.bin");
        let file = File::open(&matrix).map_err(|e| Error::io(&matrix, e))?;
        let length = file.metadata().map_err(|e| Error::io(&matrix, e))?.len();
        let mut r = BufReader::new(file);
        let mut key = [0; 8];
        r.read_exact(&mut key).map_err(|e| Error::io(&matrix, e))?;
        let gene_count = read_u64(&mut r, &matrix)?;
        let cells = read_u64(&mut r, &matrix)?;
        let entries = read_u64(&mut r, &matrix)?;
        if &key != MAGIC
            || gene_count == 0
            || gene_count > u64::from(u32::MAX)
            || cells == 0
            || cells > u64::from(u32::MAX)
            || length != file_length(cells as usize, entries)?
        {
            return Err(Error::invalid("damaged or unsupported disk index"));
        }
        let features = path.join("features.tsv");
        let mut genes = Vec::new();
        let mut seen = HashSet::new();
        let mut occupied = 0usize;
        for line in open(&features)?.lines() {
            let line = line.map_err(|e| Error::io(&features, e))?;
            let mut words = line.split('\t');
            let (Some(id), Some(name), Some(kind), None) =
                (words.next(), words.next(), words.next(), words.next())
            else {
                return Err(Error::tsv(&features, "invalid indexed feature"));
            };
            occupied = occupied.saturating_add(line.len() + id.len() + 160);
            if occupied > budget || genes.len() >= gene_count as usize {
                return Err(Error::invalid(
                    "feature axis size exceeds memory budget or index header",
                ));
            }
            let id: Arc<str> = id.into();
            if id.is_empty() || !seen.insert(id.clone()) {
                return Err(Error::tsv(&features, "empty or duplicate indexed feature"));
            }
            genes.push(Gene {
                id,
                name: name.into(),
                kind: Some(kind.into()),
                is_mito: name.starts_with("MT-"),
            });
        }
        if genes.len() != gene_count as usize {
            return Err(Error::tsv(
                &features,
                "feature count differs from index header",
            ));
        }
        Ok(Self {
            directory: path.into(),
            genes,
            cells: cells as usize,
            entries,
            budget,
        })
    }

    pub fn visit(&self, mut f: impl FnMut(usize, &str, &[(u32, u64)]) -> Result<()>) -> Result<()> {
        let path = self.directory.join("matrix.bin");
        let barcodes = self.directory.join("barcodes.tsv");
        let mut ids = open(&barcodes)?;
        let mut sizes = BufReader::new(File::open(&path).map_err(|e| Error::io(&path, e))?);
        let mut records = BufReader::new(File::open(&path).map_err(|e| Error::io(&path, e))?);
        sizes
            .seek(SeekFrom::Start(HEADER_BYTES))
            .map_err(|e| Error::io(&path, e))?;
        records
            .seek(SeekFrom::Start(HEADER_BYTES + 8 * self.cells as u64))
            .map_err(|e| Error::io(&path, e))?;
        let mut column: Vec<(u32, u64)> = Vec::new();
        let mut available = self.entries;
        let mut id = String::new();
        let mut record = [0; ENTRY_BYTES as usize];
        for cell in 0..self.cells {
            let count = read_u64(&mut sizes, &path)?;
            if count > available || count > (self.budget / 32) as u64 {
                return Err(Error::invalid(
                    "invalid disk column length or column exceeds memory budget",
                ));
            }
            available -= count;
            id.clear();
            if ids
                .read_line(&mut id)
                .map_err(|e| Error::io(&barcodes, e))?
                == 0
                || id.trim().is_empty()
                || id.trim().contains('\t')
            {
                return Err(Error::tsv(&barcodes, "invalid indexed barcode"));
            }
            column.clear();
            for _ in 0..count {
                records
                    .read_exact(&mut record)
                    .map_err(|e| Error::io(&path, e))?;
                let gene = u32::from_le_bytes(record[..4].try_into().unwrap());
                let value = u64::from_le_bytes(record[4..].try_into().unwrap());
                if gene as usize >= self.genes.len() {
                    return Err(Error::invalid("disk index feature out of range"));
                }
                if value > 0 {
                    column.push((gene, value));
                }
            }
            column.sort_unstable_by_key(|&(gene, _)| gene);
            let mut written = 0;
            for i in 0..column.len() {
                let (gene, value) = column[i];
                if written > 0 && column[written - 1].0 == gene {
                    column[written - 1].1 = column[written - 1]
                        .1
                        .checked_add(value)
                        .ok_or_else(|| Error::invalid("duplicate count sum overflows u64"))?;
                } else {
                    column[written] = (gene, value);
                    written += 1;
                }
            }
            f(cell, id.trim(), &column[..written])?;
        }
        id.clear();
        if available != 0
            || ids
                .read_line(&mut id)
                .map_err(|e| Error::io(&barcodes, e))?
                != 0
        {
            return Err(Error::invalid(
                "indexed matrix and barcode lengths disagree",
            ));
        }
        Ok(())
    }
}
