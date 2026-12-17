//! Versioned little-endian HNSW adjacency storage.
use std::{
    fs::File,
    io::{BufReader, BufWriter, Read, Write},
    path::Path,
};

use rand_hnsw_v1::SeedableRng;

use super::{Metric, NeighborConfig, Points, hnsw};
use crate::{Error, Result, output::write_atomic};

const HEADER: &[u8; 8] = b"SCGHNSW\x01";
const FNV_OFFSET: u64 = 14_695_981_039_346_656_037;

fn hash(state: &mut u64, bytes: &[u8]) {
    for &value in bytes {
        *state = (*state ^ u64::from(value)).wrapping_mul(1_099_511_628_211);
    }
}

fn identity(points: &Points, n: usize, cfg: &NeighborConfig) -> u64 {
    let mut state = FNV_OFFSET;
    let metric = match cfg.metric {
        Metric::Euclidean => 0,
        Metric::SquaredEuclidean => 1,
        Metric::Cosine => 2,
        Metric::Manhattan => 3,
    };
    hash(&mut state, &[metric, u8::from(cfg.l2_normalize)]);
    for item in [
        n,
        points.dim,
        cfg.construction_degree,
        cfg.construction_effort,
        cfg.dimensions.len(),
    ] {
        hash(&mut state, &(item as u64).to_le_bytes());
    }
    hash(&mut state, &cfg.seed.to_le_bytes());
    for &dim in &cfg.dimensions {
        hash(&mut state, &(dim as u64).to_le_bytes());
    }
    for &number in &points.data {
        hash(&mut state, &number.to_le_bytes());
    }
    state
}

pub(super) fn write(
    path: &Path,
    points: &Points,
    n: usize,
    cfg: &NeighborConfig,
    index: &hnsw::Index,
) -> Result<()> {
    write_atomic(path, |temporary| {
        let file = File::create(temporary).map_err(|err| Error::io(path, err))?;
        let mut file = BufWriter::new(file);
        let io = |err| Error::io(path, err);
        file.write_all(HEADER).map_err(io)?;
        file.write_all(&identity(points, n, cfg).to_le_bytes())
            .map_err(io)?;
        let mut checksum = FNV_OFFSET;
        let mut write_u32 = |value: u32| {
            let bytes = value.to_le_bytes();
            hash(&mut checksum, &bytes);
            file.write_all(&bytes).map_err(io)
        };
        for layers in &index.graph {
            for links in layers {
                write_u32(links.len() as u32)?;
                for &id in links {
                    write_u32(id)?;
                }
            }
        }
        file.write_all(&checksum.to_le_bytes()).map_err(io)?;
        file.flush().map_err(io)
    })
}

pub(super) fn read(
    path: &Path,
    points: &Points,
    n: usize,
    cfg: &NeighborConfig,
) -> Result<hnsw::Index> {
    let io = |err| Error::io(path, err);
    let mut file = BufReader::new(File::open(path).map_err(io)?);
    let mut header = [0; 8];
    file.read_exact(&mut header).map_err(io)?;
    if &header != HEADER {
        return Err(Error::invalid("unsupported HNSW index header"));
    }
    file.read_exact(&mut header).map_err(io)?;
    if u64::from_le_bytes(header) != identity(points, n, cfg) {
        return Err(Error::invalid(
            "HNSW index embedding identity or construction parameters differ",
        ));
    }
    let mut checksum = FNV_OFFSET;
    let mut read_u32 = || {
        let mut buffer = [0; 4];
        file.read_exact(&mut buffer).map_err(io)?;
        hash(&mut checksum, &buffer);
        Ok::<u32, Error>(u32::from_le_bytes(buffer))
    };
    let mut graph = Vec::with_capacity(n);
    let degree = cfg.construction_degree;
    let mut rng = rand_hnsw_v1::rngs::StdRng::seed_from_u64(cfg.seed);
    let mut entry = 0;
    let mut top = 0;
    let mut checked = Vec::new();
    for node in 0..n {
        let height = hnsw::level(&mut rng, degree);
        if height > top {
            entry = node;
            top = height;
        }
        let mut layers = Vec::with_capacity(height + 1);
        for layer in 0..=height {
            let cap = if layer == 0 { 2 * degree } else { degree };
            let len = read_u32()? as usize;
            if len > cap || len >= n {
                return Err(Error::invalid(
                    "HNSW index row exceeds its supported degree",
                ));
            }
            let mut links = Vec::with_capacity(len);
            for _ in 0..len {
                let id = read_u32()?;
                if id as usize >= n || id as usize == node {
                    return Err(Error::invalid("invalid HNSW index vertex ID"));
                }
                links.push(id);
            }
            checked.clear();
            checked.extend_from_slice(&links);
            checked.sort_unstable();
            if checked.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err(Error::invalid("duplicate HNSW index vertex ID"));
            }
            layers.push(links);
        }
        graph.push(layers);
    }
    file.read_exact(&mut header).map_err(io)?;
    if u64::from_le_bytes(header) != checksum || file.read(&mut [0]).map_err(io)? != 0 {
        return Err(Error::invalid(
            "HNSW index checksum or file length mismatch",
        ));
    }
    for layers in &graph {
        for (layer, links) in layers.iter().enumerate() {
            if links.iter().any(|&id| graph[id as usize].len() <= layer) {
                return Err(Error::invalid("HNSW index edge references a missing layer"));
            }
        }
    }
    Ok(hnsw::Index { graph, entry, top })
}
