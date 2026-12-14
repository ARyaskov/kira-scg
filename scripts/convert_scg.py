"""Convert one matrix from an AnnData Zarr, MuData, or Loom file to H5AD."""

import argparse
import json
import os
from pathlib import Path
import tempfile

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem, write_elem


def encode(target, kind, version):
    target.attrs["encoding-type"] = kind
    target.attrs["encoding-version"] = version


def numeric_dtype(array, name, kinds):
    dtype = np.dtype(array.dtype)
    if dtype.kind not in kinds or dtype.itemsize not in (1, 2, 4, 8):
        raise ValueError(f"{name} must be a supported numeric array")
    if dtype.kind == "f" and dtype.itemsize not in (4, 8):
        raise ValueError(f"{name} must use float32 or float64")
    return dtype


def validate_expression(block):
    if not np.isfinite(block).all() or (block < 0).any():
        raise ValueError("expression values must be finite and nonnegative")


def dense_into(parent, source, shape, block_bytes, transpose):
    source_shape = shape[::-1] if transpose else shape
    if source.shape != source_shape:
        raise ValueError("matrix dimensions do not match obs and var")

    dtype = numeric_dtype(source, "matrix", "iuf")
    output = parent.create_dataset("X", shape=shape, dtype=dtype)
    encode(output, "array", "0.2.0")
    if not all(source_shape):
        return dtype
    rows, columns = source_shape
    max_elements = max(1, block_bytes // dtype.itemsize)
    chunk_rows, chunk_columns = source.chunks or (rows, columns)
    column_step = min(columns, chunk_columns, max_elements)
    row_step = min(rows, chunk_rows, max_elements // column_step)
    for row_start in range(0, rows, row_step):
        row_range = slice(row_start, min(row_start + row_step, rows))
        for column_start in range(0, columns, column_step):
            column_range = slice(column_start, min(column_start + column_step, columns))
            block = source[row_range, column_range]
            validate_expression(block)
            if transpose:
                output[column_range, row_range] = block.T
            else:
                output[row_range, column_range] = block
    return dtype


def sparse_into(parent, source, shape, kind, block_bytes):
    if tuple(source.attrs["shape"]) != shape:
        raise ValueError("sparse matrix dimensions do not match obs and var")
    outer, inner = shape if kind == "csr_matrix" else shape[::-1]
    data = source["data"]
    indices = source["indices"]
    indptr = source["indptr"]
    if len(data.shape) != 1 or indices.shape != data.shape or indptr.shape != (outer + 1,):
        raise ValueError("invalid sparse matrix buffer dimensions")
    nnz = data.shape[0]

    output = parent.create_group("X")
    encode(output, kind, "0.1.0")
    output.attrs["shape"] = np.asarray(shape, dtype=np.int64)
    previous = 0
    buffers = (("data", data, "iuf"), ("indices", indices, "iu"), ("indptr", indptr, "iu"))
    for name, array, kinds in buffers:
        dtype = numeric_dtype(array, name, kinds)
        destination = output.create_dataset(name, shape=array.shape, dtype=dtype)
        step = max(1, block_bytes // dtype.itemsize)
        for start in range(0, array.shape[0], step):
            stop = min(start + step, array.shape[0])
            block = array[start:stop]
            if name == "data":
                validate_expression(block)
            elif name == "indices":
                if (block < 0).any() or (block >= inner).any():
                    raise ValueError("sparse indices exceed matrix dimensions")
            else:
                if ((start == 0 and block[0] != 0)
                        or int(block[0]) < previous or (block[1:] < block[:-1]).any()):
                    raise ValueError("invalid sparse pointers")
                previous = int(block[-1])
            destination[start:stop] = block
    if previous != nnz:
        raise ValueError("sparse pointers do not span the stored entries")
    return np.dtype(data.dtype)


def component(name, field):
    if not name or name in {".", ".."} or "/" in name or "\0" in name:
        raise ValueError(f"{field} must be a single group or dataset name")
    return name


def group_element(group, path):
    # Traverse explicitly so this works with both Zarr groups and HDF5 groups.
    for name in path.split("/"):
        group = group[name]
    return group


def check_axis(frame, name):
    index = frame.index
    if (not index.is_unique
            or any(not isinstance(value, str) or not value or "\0" in value for value in index)):
        raise ValueError(f"{name} identifiers must be unique nonempty strings")
    if index.name in frame.columns:
        frame.index = index.rename(None)
    return frame


def anndata_axes(root, layer):
    obs = read_elem(root["obs"])
    if layer == "X":
        return root["X"], obs, read_elem(root["var"])
    if layer == "raw":
        return root["raw"]["X"], obs, read_elem(root["raw"]["var"])
    return root["layers"][layer.removeprefix("layers/")], obs, read_elem(root["var"])


def append_global_obs(root, modality, local):
    global_obs = read_elem(root["obs"])
    mapping = np.asarray(group_element(root, f"obsmap/{modality}"))
    # Recent writers may use one column for an axis annotation.
    if mapping.shape == (len(global_obs), 1):
        mapping = mapping[:, 0]
    if mapping.shape != (len(global_obs),) or mapping.dtype.kind not in "iu":
        raise ValueError("invalid MuData obsmap dimensions or type")
    present = np.flatnonzero(mapping)
    local_positions = mapping[present]
    order = np.argsort(local_positions, kind="stable")
    sorted_positions = local_positions[order]
    if not np.array_equal(sorted_positions, np.arange(1, len(local) + 1, dtype=np.int64)):
        raise ValueError("MuData obsmap must map every modality observation exactly once")
    aligned = global_obs.iloc[present[order]]
    if not np.array_equal(aligned.index, local.index):
        raise ValueError("MuData obsmap and modality observation identities disagree")
    aligned = aligned.loc[:, ~aligned.columns.isin(local.columns)]
    return pd.concat([local, aligned], axis=1)


def loom_axis(group, id_column):
    ids = group[id_column]
    if ids.ndim != 1:
        raise ValueError(f"Loom identifier attribute {id_column} must be one-dimensional")

    columns = {}
    skipped = []
    for name, attr in group.items():
        if not isinstance(attr, h5py.Dataset) or attr.shape != ids.shape:
            skipped.append(name)
            continue
        if h5py.check_string_dtype(attr.dtype):
            columns[name] = attr.asstr()[:]
        elif attr.dtype.kind in "iufb":
            columns[name] = attr[:]
        else:
            skipped.append(name)
    if id_column not in columns:
        raise ValueError(f"Loom identifier attribute {id_column} must contain strings or integers")
    identifiers = columns[id_column]
    if not h5py.check_string_dtype(ids.dtype):
        if ids.dtype.kind not in "iu":
            raise ValueError(f"Loom identifier attribute {id_column} must contain strings or integers")
        identifiers = identifiers.astype(str)
    return pd.DataFrame(columns, index=pd.Index(identifiers)), skipped


def convert(source, output, args, format_name):
    modality = args.modality
    loom = format_name == "loom"
    info = {"source_format": format_name, "source_layer": args.layer}
    if loom:
        matrix_path = "matrix" if args.layer == "X" else args.layer
        matrix = group_element(source, matrix_path)
        obs, skipped_obs = loom_axis(source["col_attrs"], args.cell_id or "CellID")
        var, skipped_var = loom_axis(source["row_attrs"], args.feature_id or "Accession")
        if "gene_name" not in var and "Gene" in var:
            var["gene_name"] = var["Gene"]
        info["skipped_obs_attributes"] = skipped_obs
        info["skipped_var_attributes"] = skipped_var
    else:
        root = group_element(source, f"mod/{modality}") if modality else source
        if modality:
            info["modality"] = modality
            info["included_global_obs"] = args.include_global_obs
        matrix, obs, var = anndata_axes(root, args.layer)
        if args.include_global_obs:
            check_axis(obs, "cell")
            obs = append_global_obs(source, modality, obs)

    obs, var = check_axis(obs, "cell"), check_axis(var, "feature")
    annotate_feature_type = args.feature_type is not None
    has_feature_type = "feature_type" in var or "feature_types" in var
    if annotate_feature_type and has_feature_type:
        raise ValueError("--feature-type conflicts with existing feature type annotations")
    if not has_feature_type and (annotate_feature_type or modality is not None):
        if annotate_feature_type:
            var["feature_type"] = args.feature_type
        else:
            var["feature_type"] = "Gene Expression" if modality == "rna" else modality
    shape = (len(obs), len(var))
    encode(output, "anndata", "0.1.0")
    matrix_kind = "array" if loom else matrix.attrs.get("encoding-type")
    matrix_version = "0.2.0" if loom else matrix.attrs.get("encoding-version")
    if matrix_kind in ("csr_matrix", "csc_matrix") and matrix_version == "0.1.0":
        dtype = sparse_into(output, matrix, shape, matrix_kind, args.block_bytes)
    elif matrix_kind == "array" and matrix_version == "0.2.0":
        dtype = dense_into(output, matrix, shape, args.block_bytes, loom)
    else:
        raise ValueError(f"unsupported expression encoding {matrix_kind!r} {matrix_version!r}")

    write_elem(output, "obs", obs)
    write_elem(output, "var", var)
    uns = {"kira_scg_conversion": info}
    if args.counts:
        kind = "raw_integer_counts" if dtype.kind in "iu" else "raw_real_counts"
        uns["kira_scg"] = {"expression_scale": json.dumps({"kind": kind})}
    elif not loom and args.layer == "X":
        if "uns/kira_scg/expression_scale" in root:
            encoded_scale = read_elem(group_element(root, "uns/kira_scg/expression_scale"))
            uns["kira_scg"] = {"expression_scale": encoded_scale}
        if "uns/log1p" in root:
            uns["log1p"] = read_elem(group_element(root, "uns/log1p"))
    write_elem(output, "uns", uns)


def positive_integer(text):
    parsed = int(text)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("value must be positive")
    return parsed


def convert_path(args):
    format_name = {".zarr": "zarr", ".h5mu": "h5mu", ".loom": "loom"}.get(
        args.input.suffix.lower()
    )
    if format_name is None:
        raise ValueError("input path must end in .zarr, .h5mu, or .loom")
    if (format_name == "h5mu") != bool(args.modality):
        raise ValueError("MuData requires --modality and it applies only to .h5mu input")
    if args.modality:
        component(args.modality, "modality")
    if args.include_global_obs and format_name != "h5mu":
        raise ValueError("--include-global-obs applies only to .h5mu input")
    if format_name != "loom" and (args.cell_id is not None or args.feature_id is not None):
        raise ValueError("--cell-id and --feature-id apply only to Loom input")
    if args.cell_id is not None:
        component(args.cell_id, "cell ID attribute")
    if args.feature_id is not None:
        component(args.feature_id, "feature ID attribute")
    if args.feature_type is not None and (not args.feature_type.strip() or "\0" in args.feature_type):
        raise ValueError("feature type must be nonempty text")
    if args.layer.startswith("layers/"):
        component(args.layer.removeprefix("layers/"), "layer")
    elif args.layer != "X" and (args.layer != "raw" or format_name == "loom"):
        raise ValueError("layer must be X, layers/<name>, or raw (AnnData only)")
    if args.out.suffix.lower() != ".h5ad":
        raise ValueError("output path must end in .h5ad")
    if args.out.exists():
        raise FileExistsError(args.out)

    # Publish only a complete file and preserve any destination created concurrently.
    with tempfile.TemporaryDirectory(dir=args.out.parent) as directory:
        temporary = Path(directory) / args.out.name
        with h5py.File(temporary, "w") as output:
            if format_name == "zarr":
                import zarr

                source = zarr.open_group(str(args.input), mode="r")
                convert(source, output, args, format_name)
            else:
                with h5py.File(args.input, "r") as source:
                    convert(source, output, args, format_name)
        os.link(temporary, args.out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--layer", default="X", help="X, layers/<name>, or raw")
    parser.add_argument("--modality", help="required modality name for MuData")
    parser.add_argument("--include-global-obs", action="store_true",
                        help="align additional MuData observation metadata using obsmap")
    parser.add_argument("--cell-id", help="Loom column attribute containing cell IDs")
    parser.add_argument("--feature-id", help="Loom row attribute containing feature IDs")
    parser.add_argument("--feature-type", help="feature type for inputs without a type annotation")
    parser.add_argument("--counts", action="store_true",
                        help="declare that the selected matrix contains original counts")
    parser.add_argument("--block-bytes", type=positive_integer, default=8 * 1024**2,
                        help="maximum matrix slice size, with a minimum of one value")
    args = parser.parse_args()
    try:
        convert_path(args)
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
