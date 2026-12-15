//! A bounded, versioned projection checkpoint for the integrated analysis.
use std::{
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    path::Path,
};

use serde_json::Value;

use super::{Config, selected};
use crate::{
    Error, Result,
    output::write_atomic,
    pca::PCAResult,
    pipeline::{PcaSummary, QcResult},
    scale::ScalingParameters,
    types::RawCounts,
};

const MAGIC: &[u8; 8] = b"SCGPCA\0\x01";
const FNV_OFFSET: u64 = 14_695_981_039_346_656_037;
const IO_BYTES: usize = 4096;
const MAX_DIAGNOSTICS: usize = 16 * 1024 * 1024;

fn hash(state: &mut u64, bytes: &[u8]) {
    for &byte in bytes {
        *state = (*state ^ u64::from(byte)).wrapping_mul(1_099_511_628_211);
    }
}

struct Digest<T> {
    inner: T,
    checksum: u64,
    size: u64,
}

impl<T> Digest<T> {
    fn new(inner: T) -> Self {
        Self {
            inner,
            checksum: FNV_OFFSET,
            size: 0,
        }
    }

    fn update(&mut self, bytes: &[u8]) {
        hash(&mut self.checksum, bytes);
        self.size += bytes.len() as u64;
    }
}

impl<T: Write> Write for Digest<T> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let count = self.inner.write(bytes)?;
        self.update(&bytes[..count]);
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

impl<T: Read> Read for Digest<T> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let count = self.inner.read(bytes)?;
        self.update(&bytes[..count]);
        Ok(count)
    }
}

fn input_identity(qc: &QcResult, config: &Config) -> Result<u64> {
    if !config.regress.is_empty() {
        return Err(Error::invalid(
            "PCA checkpoints currently require analysis without regression",
        ));
    }
    let mut state = FNV_OFFSET;
    for field in [
        qc.dataset.n_cells(),
        qc.dataset.n_genes(),
        qc.dataset.nnz(),
        config.components,
        config.oversample,
        config.power_iters,
        config.hvg_top,
        config.threads.unwrap_or(0),
    ] {
        hash(&mut state, &(field as u64).to_le_bytes());
    }
    hash(&mut state, env!("CARGO_PKG_VERSION").as_bytes());
    hash(&mut state, &config.seed.to_le_bytes());
    hash(&mut state, &config.scale_factor.to_le_bytes());
    hash(
        &mut state,
        &[
            u8::from(config.scaling.center),
            u8::from(config.scaling.scale),
            u8::from(config.scaling.clip_max.is_some()),
            u8::from(config.exact_pca),
            u8::from(config.weight_scores),
            u8::from(cfg!(feature = "threads")),
        ],
    );
    // Krylov width depends on the configured workspace. Do not silently
    // accept a final-iterate checkpoint or one from a different budget.
    if config.krylov_pca && !config.exact_pca {
        hash(&mut state, b"block-krylov-v1");
        hash(
            &mut state,
            &(config.memory_budget_bytes as u64).to_le_bytes(),
        );
    }
    if let Some(clip) = config.scaling.clip_max {
        hash(&mut state, &clip.to_le_bytes());
    }
    let mut string = |s: &str| {
        hash(&mut state, &(s.len() as u64).to_le_bytes());
        hash(&mut state, s.as_bytes());
    };
    for cell in qc.dataset.cells() {
        string(&cell.id);
    }
    for gene in qc.dataset.genes() {
        string(&gene.id);
        string(&gene.name);
        string(gene.feature_type());
    }
    let matrix = qc.dataset.matrix();
    for value in matrix.col_ptr() {
        hash(&mut state, &value.to_le_bytes());
    }
    for value in matrix.row_idx() {
        hash(&mut state, &value.to_le_bytes());
    }
    for value in matrix.values() {
        hash(&mut state, &value.to_le_bytes());
    }
    match qc.raw_counts() {
        Some(RawCounts::Integer(values)) if values.len() == qc.dataset.nnz() => {
            hash(&mut state, &[0]);
            for value in values {
                hash(&mut state, &value.to_le_bytes());
            }
        }
        Some(RawCounts::Real(values)) if values.len() == qc.dataset.nnz() => {
            hash(&mut state, &[1]);
            for value in values {
                hash(&mut state, &value.to_le_bytes());
            }
        }
        _ => return Err(Error::invalid("PCA checkpoints require aligned raw counts")),
    }
    Ok(state)
}

struct Layout {
    genes: Vec<usize>,
    components: usize,
    loadings: usize,
    scores: usize,
}

impl Layout {
    fn new(qc: &QcResult, cfg: &Config) -> Result<Self> {
        let genes = selected(qc, cfg)?;
        let rows = qc.dataset.n_cells();
        let components = cfg.components.min(genes.len()).min(rows);
        if rows < 2 || components == 0 {
            return Err(Error::invalid("PCA checkpoint dimensions are empty"));
        }
        let overflow = || Error::invalid("PCA checkpoint dimensions overflow");
        let loadings = components.checked_mul(genes.len()).ok_or_else(overflow)?;
        let scores = components.checked_mul(rows).ok_or_else(overflow)?;
        Ok(Self {
            genes,
            components,
            loadings,
            scores,
        })
    }

    fn numeric_values(&self) -> Option<usize> {
        self.loadings
            .checked_add(self.scores)?
            .checked_add(self.components.checked_mul(2)?)
    }

    fn file_bytes(&self, diagnostics: usize) -> Option<usize> {
        // Magic, identity, diagnostics length, and trailing checksum each occupy eight bytes.
        32usize
            .checked_add(self.numeric_values()?.checked_mul(4)?)?
            // Each selected feature uses an index and six f64 scaling statistics.
            .checked_add(self.genes.len().checked_mul(56)?)?
            .checked_add(diagnostics)
    }

    fn check_budget(&self, diagnostics: usize, cfg: &Config) -> Result<()> {
        let estimate = (|| {
            self.numeric_values()?
                .checked_mul(size_of::<f32>())?
                .checked_add(
                    self.genes
                        .len()
                        .checked_mul(size_of::<usize>() + size_of::<ScalingParameters>())?,
                )?
                // Allow for expanded JSON values and map storage during decoding.
                .checked_add(diagnostics.checked_mul(64)?)?
                .checked_add(IO_BYTES)
        })();
        if diagnostics > MAX_DIAGNOSTICS
            || !estimate
                .is_some_and(|bytes| bytes <= cfg.memory_budget_bytes.min(isize::MAX as usize))
        {
            return Err(Error::invalid("PCA checkpoint exceeds its memory budget"));
        }
        Ok(())
    }
}

fn scaling_values(scaling: &ScalingParameters) -> [f64; 6] {
    [
        scaling.mean,
        scaling.sample_variance,
        scaling.standard_deviation,
        scaling.offset,
        scaling.multiplier,
        scaling.implicit_zero,
    ]
}

fn scaling_from(gene: usize, values: [f64; 6]) -> Result<ScalingParameters> {
    let [
        mean,
        sample_variance,
        standard_deviation,
        offset,
        multiplier,
        implicit_zero,
    ] = values;
    if !values.into_iter().all(f64::is_finite)
        || sample_variance < 0.0
        || standard_deviation < 0.0
        || multiplier < 0.0
    {
        return Err(Error::invalid("invalid PCA checkpoint scaling statistics"));
    }
    Ok(ScalingParameters {
        gene,
        mean,
        sample_variance,
        standard_deviation,
        offset,
        multiplier,
        implicit_zero,
    })
}

fn json_error(error: serde_json::Error) -> Error {
    Error::invalid(format!("invalid PCA checkpoint diagnostics: {error}"))
}

/// Save the completed projection. The checkpoint contains retained IDs only
/// through their input checksum and does not persist the expression matrices.
pub fn save(
    path: &Path,
    qc: &QcResult,
    config: &Config,
    scaling: &[ScalingParameters],
    diagnostics: &Value,
) -> Result<()> {
    let identity = input_identity(qc, config)?;
    let layout = Layout::new(qc, config)?;
    let pca = qc
        .pca
        .as_ref()
        .ok_or_else(|| Error::invalid("no PCA result to checkpoint"))?;
    if pca.genes != layout.genes
        || pca.components.len() != layout.loadings
        || pca.scores.len() != layout.scores
        || pca.explained_variance.len() != layout.components
        || pca.explained_variance_ratio.len() != layout.components
        || scaling.len() != layout.genes.len()
    {
        return Err(Error::invalid(
            "PCA checkpoint data do not match the selected axes",
        ));
    }
    let mut counter = Digest::new(io::sink());
    serde_json::to_writer(&mut counter, diagnostics).map_err(json_error)?;
    let diagnostics_size = usize::try_from(counter.size)
        .map_err(|_| Error::invalid("PCA checkpoint diagnostics overflow"))?;
    layout.check_budget(diagnostics_size, config)?;
    let io = |error| Error::io(path, error);
    write_atomic(path, |temporary| {
        let file = File::create(temporary).map_err(io)?;
        let mut file = Digest::new(BufWriter::with_capacity(IO_BYTES, file));
        file.write_all(MAGIC).map_err(io)?;
        file.write_all(&identity.to_le_bytes()).map_err(io)?;
        file.write_all(&counter.size.to_le_bytes()).map_err(io)?;
        for (&gene, param) in layout.genes.iter().zip(scaling) {
            if param.gene != gene {
                return Err(Error::invalid(
                    "PCA checkpoint scaling features are misaligned",
                ));
            }
            let values = scaling_values(param);
            scaling_from(gene, values)?;
            file.write_all(&(gene as u64).to_le_bytes()).map_err(io)?;
            for value in values {
                file.write_all(&value.to_le_bytes()).map_err(io)?;
            }
        }
        for values in [
            &pca.components,
            &pca.scores,
            &pca.explained_variance,
            &pca.explained_variance_ratio,
        ] {
            for &value in values {
                if !value.is_finite() {
                    return Err(Error::invalid(
                        "non-finite PCA value cannot be checkpointed",
                    ));
                }
                file.write_all(&value.to_le_bytes()).map_err(io)?;
            }
        }
        serde_json::to_writer(&mut file, diagnostics).map_err(json_error)?;
        file.inner
            .write_all(&file.checksum.to_le_bytes())
            .map_err(io)?;
        file.flush().map_err(io)
    })
}

fn read<const N: usize>(reader: &mut impl Read, path: &Path) -> Result<[u8; N]> {
    let mut buffer = [0; N];
    reader
        .read_exact(&mut buffer)
        .map_err(|error| Error::io(path, error))?;
    Ok(buffer)
}

/// Restore the projection after the ordinary preprocessing pipeline. No
/// state is changed until dimensions, layout, identity and checksum agree.
pub fn resume(
    path: &Path,
    qc: &mut QcResult,
    config: &Config,
) -> Result<(Vec<ScalingParameters>, Value)> {
    let identity = input_identity(qc, config)?;
    let layout = Layout::new(qc, config)?;
    let io = |error| Error::io(path, error);
    let file = File::open(path).map_err(io)?;
    let file_size = file.metadata().map_err(io)?.len();
    let mut file = Digest::new(BufReader::with_capacity(IO_BYTES, file));
    if &read::<8>(&mut file, path)? != MAGIC {
        return Err(Error::invalid("unsupported PCA checkpoint format"));
    }
    if u64::from_le_bytes(read(&mut file, path)?) != identity {
        return Err(Error::invalid(
            "PCA checkpoint input or projection settings differ",
        ));
    }
    let diagnostics_size = usize::try_from(u64::from_le_bytes(read(&mut file, path)?))
        .map_err(|_| Error::invalid("PCA checkpoint diagnostics overflow"))?;
    layout.check_budget(diagnostics_size, config)?;
    if layout
        .file_bytes(diagnostics_size)
        .map(|bytes| bytes as u64)
        != Some(file_size)
    {
        return Err(Error::invalid(
            "PCA checkpoint file length does not match its dimensions",
        ));
    }
    let mut scaling = Vec::with_capacity(layout.genes.len());
    for &gene in &layout.genes {
        if u64::from_le_bytes(read(&mut file, path)?) != gene as u64 {
            return Err(Error::invalid("PCA checkpoint feature order differs"));
        }
        let mut values = [0.0; 6];
        for value in &mut values {
            *value = f64::from_le_bytes(read(&mut file, path)?);
        }
        scaling.push(scaling_from(gene, values)?);
    }
    let mut read_values = |len| {
        let mut values = Vec::with_capacity(len);
        for _ in 0..len {
            let value = f32::from_le_bytes(read(&mut file, path)?);
            if !value.is_finite() {
                return Err(Error::invalid("non-finite PCA checkpoint value"));
            }
            values.push(value);
        }
        Ok(values)
    };
    let pca = PCAResult {
        components: read_values(layout.loadings)?,
        scores: read_values(layout.scores)?,
        explained_variance: read_values(layout.components)?,
        explained_variance_ratio: read_values(layout.components)?,
        genes: layout.genes,
    };
    let diagnostics =
        serde_json::from_reader(file.by_ref().take(diagnostics_size as u64)).map_err(json_error)?;
    if u64::from_le_bytes(read(&mut file.inner, path)?) != file.checksum
        || file.inner.read(&mut [0]).map_err(io)? != 0
    {
        return Err(Error::invalid(
            "PCA checkpoint checksum or file length mismatch",
        ));
    }
    qc.summary.pca = Some(PcaSummary {
        components: config.components,
        actual_components: layout.components,
        oversample: config.oversample,
        power_iters: config.power_iters,
    });
    qc.pca = Some(pca);
    Ok((scaling, diagnostics))
}

#[cfg(test)]
mod tests {
    use std::{fs, mem::DropGuard, sync::Arc};

    use super::*;
    use crate::{
        analysis::{preprocess, project},
        types::{Cell, CscInput, Dataset, Gene},
    };

    fn fixture(cfg: &Config, multiplier: u64, swap_labels: bool) -> QcResult {
        let cells = [0, 1, 2, 3]
            .into_iter()
            .map(|i| {
                let i = if swap_labels && i < 2 { 1 - i } else { i };
                Cell {
                    id: Arc::from(format!("cell{i}")),
                }
            })
            .collect();
        let genes = [0, 1, 2, 3]
            .into_iter()
            .map(|i| {
                let id = Arc::from(format!("gene{i}"));
                Gene {
                    id,
                    name: Arc::from("shared_symbol"),
                    kind: None,
                    is_mito: false,
                }
            })
            .collect();
        let counts = [5, 3, 2, 1, 4, 1, 1, 2]
            .into_iter()
            .map(|x| x * multiplier)
            .collect();
        let data = Dataset::new_integer(
            CscInput {
                n_cells: 4,
                n_genes: 4,
                col_ptr: vec![0, 2, 4, 6, 8],
                row_idx: vec![0, 1, 1, 2, 2, 3, 0, 3],
                values: counts,
            },
            genes,
            cells,
        )
        .unwrap();
        preprocess(data, cfg).unwrap().0
    }

    fn equal_diagnostics(a: &Value, b: &Value) -> bool {
        match (a, b) {
            (Value::Object(a), Value::Object(b)) => {
                a.len() == b.len()
                    && a.iter().all(|(key, value)| {
                        b.get(key)
                            .is_some_and(|other| equal_diagnostics(value, other))
                    })
            }
            (Value::Array(a), Value::Array(b)) => {
                a.len() == b.len() && a.iter().zip(b).all(|(a, b)| equal_diagnostics(a, b))
            }
            (Value::Number(a), Value::Number(b)) if a.is_f64() && b.is_f64() => {
                // JSON decimal decoding can differ by one ULP in the default serde_json build.
                let (a, b) = (a.as_f64().unwrap(), b.as_f64().unwrap());
                (a - b).abs() <= f64::EPSILON * a.abs().max(b.abs())
            }
            _ => a == b,
        }
    }

    #[test]
    fn round_trip_checks_identity_budget_and_file_integrity() {
        let mut cfg = Config {
            components: 2,
            all_genes: true,
            exact_pca: true,
            ..Config::default()
        };
        cfg.filter.initial_min_cells = 1;
        cfg.filter.initial_min_genes = 1;
        cfg.filter.min_genes = 0;
        let path =
            std::env::temp_dir().join(format!("kira-scg-{}-projection.pca", std::process::id()));
        let guard = DropGuard::new(path, |p| {
            let _ = fs::remove_file(p);
        });
        let path = guard.as_path();
        let mut computed = fixture(&cfg, 1, false);
        let (params, expected_diagnostics) = project(&mut computed, &cfg).unwrap();
        save(path, &computed, &cfg, &params, &expected_diagnostics).unwrap();

        let mut restored = fixture(&cfg, 1, false);
        let mut downstream_cfg = cfg.clone();
        downstream_cfg.prune = 0.5;
        let (roundtrip, diagnostics) = resume(path, &mut restored, &downstream_cfg).unwrap();
        assert!(equal_diagnostics(&diagnostics, &expected_diagnostics));
        assert_eq!(roundtrip.len(), params.len());
        for (a, b) in roundtrip.iter().zip(&params) {
            assert_eq!(a.gene, b.gene);
            assert_eq!(scaling_values(a), scaling_values(b));
        }
        let observed = restored.pca.unwrap();
        let expected = computed.pca.unwrap();
        assert_eq!(observed.genes, expected.genes);
        assert_eq!(observed.components, expected.components);
        assert_eq!(observed.scores, expected.scores);
        assert_eq!(observed.explained_variance, expected.explained_variance);
        assert_eq!(
            observed.explained_variance_ratio,
            expected.explained_variance_ratio
        );
        assert_eq!(restored.summary.pca.unwrap().actual_components, 2);

        let mut altered = fixture(&cfg, 2, false);
        assert!(resume(path, &mut altered, &cfg).is_err());
        assert!(altered.pca.is_none());
        assert!(resume(path, &mut fixture(&cfg, 1, true), &cfg).is_err());

        let mut other = cfg.clone();
        other.seed += 1;
        assert!(resume(path, &mut fixture(&cfg, 1, false), &other).is_err());
        other = cfg.clone();
        other.feature_ids = vec![
            "gene3".into(),
            "gene2".into(),
            "gene1".into(),
            "gene0".into(),
        ];
        other.all_genes = false;
        assert!(resume(path, &mut fixture(&cfg, 1, false), &other).is_err());
        other = cfg.clone();
        other.regress = vec!["n_counts".into()];
        assert!(resume(path, &mut fixture(&cfg, 1, false), &other).is_err());
        other = cfg.clone();
        other.memory_budget_bytes = 1;
        assert!(resume(path, &mut fixture(&cfg, 1, false), &other).is_err());

        let mut corrupted = fs::read(path).unwrap();
        *corrupted.last_mut().unwrap() ^= 1;
        fs::write(path, &corrupted).unwrap();
        assert!(resume(path, &mut fixture(&cfg, 1, false), &cfg).is_err());
        corrupted.pop();
        fs::write(path, &corrupted).unwrap();
        assert!(resume(path, &mut fixture(&cfg, 1, false), &cfg).is_err());
    }
}
