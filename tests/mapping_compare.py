"""Score label, continuous and fixed-manifold transfer, using strict ID joins."""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import correlation, mean

def table(path, key):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {row[key]: row for row in rows}
    if len(result) != len(rows):
        raise ValueError(f"Duplicate keys in {path}")
    return result

def coordinates(path):
    raw = table(path, "id")
    rows = {key: tuple(float(value) for field, value in row.items() if field != "id")
            for key, row in raw.items()}
    if any(len(row) != 2 or not all(map(math.isfinite, row)) for row in rows.values()):
        raise ValueError(f"Invalid manifold in {path}")
    return rows

def evaluate(native, ref, r_map, truth_path):
    truth = table(truth_path, "id")
    predictions = table(native / "predictions.tsv", "id")
    r_predictions = table(ref / "predictions.tsv", "id")
    reference = table(ref / "metadata.tsv", "id")
    r_depth = table(ref / "depth.tsv", "id")
    reference_positions = coordinates(r_map / "reference-umap.tsv")
    native_positions = coordinates(native / "umap.tsv")
    fixed_native_positions = coordinates(native / "reference-umap.tsv")
    if fixed_native_positions != reference_positions:
        raise ValueError("Native projection changed the reference coordinates")
    r_map_rows = table(r_map / "mapped.tsv", "id")
    r_positions = {k: tuple(float(v) for c, v in row.items() if c not in ("id", "label"))
                   for k, row in r_map_rows.items()}
    if not predictions or not (native_positions.keys() == r_positions.keys() == predictions.keys()
                               == r_predictions.keys() == r_depth.keys()):
        raise ValueError("Query prediction or projection identities disagree")
    if not reference or reference_positions.keys() != reference.keys():
        raise ValueError("Reference metadata and manifold identities disagree")
    if set(truth) != set(predictions) | set(reference) or set(predictions) & set(reference):
        raise ValueError("Expected a disjoint partition of labeled donor cells")
    if any(len(point) != 2 or not all(map(math.isfinite, point)) for point in r_positions.values()):
        raise ValueError("Invalid reference projection")
    gold = {i: truth[i]["label"] for i in predictions}
    counts = Counter(row["label"] for row in reference.values())
    types = set(gold.values())
    rare = {i for i in gold if 0 < counts[gold[i]] * 100 <= len(reference)}

    def accuracy(predicted):
        return mean(predicted[i]["label"] == label for i, label in gold.items())

    def macro_f1(predicted):
        predicted_counts = Counter(row["label"] for row in predicted.values())
        positive_counts = Counter(gold.values())
        hits = Counter(label for i, label in gold.items() if predicted[i]["label"] == label)
        return mean(2 * hits[label] / (predicted_counts[label] + positive_counts[label])
                    for label in types)

    def rare_hits(predicted):
        return sum(predicted[i]["label"] == gold[i] for i in rare)
    x = [float(predictions[i]["depth"]) for i in gold]
    y = [float(r_depth[i]["depth"]) for i in gold]
    def nearest_reference(position):
        return min(reference_positions, key=lambda j: (math.dist(position, reference_positions[j]), j))
    native_neighbor = {i: nearest_reference(pos) for i, pos in native_positions.items()}
    r_neighbor = {i: nearest_reference(pos) for i, pos in r_positions.items()}
    return {
        "query_cells": len(gold),
        "accuracy_native": accuracy(predictions),
        "accuracy_seurat_anchor_transfer": accuracy(r_predictions),
        "accuracy_seurat_mapquery": accuracy(r_map_rows),
        "macro_f1_native": macro_f1(predictions),
        "macro_f1_seurat_anchor_transfer": macro_f1(r_predictions),
        "rare_cells": len(rare),
        "rare_hits_native": rare_hits(predictions),
        "rare_hits_seurat_anchor_transfer": rare_hits(r_predictions),
        "categorical_agreement_native_seurat": mean(predictions[i]["label"] == r_predictions[i]["label"] for i in gold),
        "continuous_correlation_native_seurat": correlation(x, y),
        "continuous_rmse_native_seurat": math.sqrt(mean((a-b)**2 for a, b in zip(x,y))),
        "nearest_reference_label_accuracy_native_umap": mean(reference[native_neighbor[i]]["label"] == gold[i] for i in gold),
        "nearest_reference_label_accuracy_seurat_umap": mean(reference[r_neighbor[i]]["label"] == gold[i] for i in gold),
        "nearest_reference_cell_agreement_native_seurat_umap": mean(native_neighbor[i] == r_neighbor[i] for i in gold),
        "mean_coordinate_distance_native_seurat_umap": mean(math.dist(native_positions[i], r_positions[i]) for i in gold),
    }

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("seurat", type=Path)
    parser.add_argument("seurat_map", type=Path)
    parser.add_argument("truth", type=Path)
    a = parser.parse_args()
    print(json.dumps(evaluate(a.native, a.seurat, a.seurat_map, a.truth), indent=2, allow_nan=False))
