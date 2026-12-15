"""Prepare fixed, label-blind public validation cohorts from the publisher files."""
import csv
import gzip
import hashlib
from pathlib import Path
import sys
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

PINS = {
    "large.tar.gz": "3f35f37ff344bc9b32f97cd003ac986ebb9b5d7f31006c53dff4cb38da267931",
    "ten.h5": "ebc5dedc938830e20f8e1aafb893b0a9e0bf88584f3ef2d00b232dd277a188af",
    "human1.gz": "6fdee6c7f0c2c3098f851c761d7fafa4f9a359af200703258f7fda255ddd3e69",
    "human2.gz": "376bbea51a35096b56e3e30b36e33b8a43ead9abcf5c5c87b4fcbfd04e76d5d7",
}


def select(ids, n):
    assert len(set(ids)) == len(ids) >= n
    return sorted(sorted(range(len(ids)), key=lambda i: hashlib.sha256(ids[i].encode()).digest())[:n])


def write_mex(path, features, names, counts):
    assert counts.shape == (len(features), len(names))
    assert np.issubdtype(counts.dtype, np.integer) and counts.min() >= 0
    path.mkdir()
    with (path / "genes.tsv").open("w") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(features)
    (path / "barcodes.tsv").write_text("\n".join(names) + "\n")
    with gzip.open(path / "matrix.mtx.gz", "wb", compresslevel=2) as f:
        mmwrite(f, counts, field="integer", symmetry="general")
    print(path.name, counts.shape, counts.nnz, flush=True)


def large(directory):
    with tarfile.open(directory / "large.tar.gz", "r:gz") as archive:
        for member in archive:
            if not member.isfile():
                continue
            data = archive.extractfile(member)
            if member.name.endswith("barcodes.tsv"):
                ids = data.read().decode().splitlines()
                chosen = select(ids, 2000)
            elif member.name.endswith("genes.tsv"):
                genes = [s.split("\t") for s in data.read().decode().splitlines()]
            elif member.name.endswith("matrix.mtx"):
                line = data.readline()
                while line.startswith(b"%"):
                    line = data.readline()
                rows, cols, nnz = map(int, line.split())
                assert (rows, cols) == (len(genes), len(ids))
                print("PBMC68k source", rows, cols, nnz, flush=True)
                ix = np.full(cols, -1, dtype=int)
                ix[chosen] = np.arange(len(chosen))
                parts = []
                seen = 0
                for frame in pd.read_csv(data, sep=r"\s+", header=None, chunksize=250000):
                    x = frame.to_numpy()
                    seen += len(x)
                    new = ix[x[:, 1].astype(int) - 1]
                    keep = new >= 0
                    block = x[keep]
                    assert np.all(block == np.floor(block))
                    parts.append((block[:, 0].astype(int)-1, new[keep], block[:, 2].astype(int)))
                assert seen == nnz
                row, column, value = map(np.concatenate, zip(*parts))
                counts = sparse.coo_matrix((value, (row, column)), shape=(rows, len(chosen)))
                write_mex(directory / "pbmc68k", genes, [ids[i] for i in chosen], counts)


def ten(directory):
    with h5py.File(directory / "ten.h5") as f:
        m = f["matrix"]
        names = m["barcodes"].asstr()[:]
        chosen = select(names, 2000)
        indptr = m["indptr"][:]
        features = list(zip(m["features/id"].asstr()[:], m["features/name"].asstr()[:]))
        print("PBMC10k source", m["shape"][:], m["data"].size, flush=True)
        assert set(m["features/feature_type"].asstr()[:]) == {"Gene Expression"}
        blocks = []
        for k in range(0, len(chosen), 100):
            col = chosen[k:k+100]
            left, right = col[0], col[-1]+1
            loc = slice(indptr[left], indptr[right])
            block = sparse.csc_matrix((m["data"][loc], m["indices"][loc],
                                       indptr[left:right+1]-indptr[left]), shape=(len(features), right-left))
            blocks.append(block[:, np.array(col)-left])
        write_mex(directory / "pbmc10k", features, names[chosen], sparse.hstack(blocks))


def pancreas(directory):
    matrices, names, truth = [], [], []
    for donor in ("human1", "human2"):
        with gzip.open(directory / (donor + ".gz"), "rt") as f:
            fields = next(csv.reader(f))[3:]
            if not matrices:
                features = fields
            assert fields == features and len(set(fields)) == len(fields)
            rows = []
            for line in f:
                ident, barcode, label, rest = line.rstrip().split(",", 3)
                values = np.fromstring(rest, dtype=np.int32, sep=",")
                assert len(values) == len(fields) and np.all(values >= 0)
                rows.append(sparse.csr_matrix(values))
                names.append(ident)
                truth.append((ident, donor, barcode, label))
            matrices.append(sparse.vstack(rows))
    assert len(set(names)) == len(names)
    write_mex(directory / "pancreas", list(zip(features, features)), names, sparse.vstack(matrices).T)
    with (directory / "truth.tsv").open("w") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "batch_id", "barcode", "label"])
        writer.writerows(truth)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    for name, expected in PINS.items():
        with (root / name).open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == expected
    large(root)
    ten(root)
    pancreas(root)
