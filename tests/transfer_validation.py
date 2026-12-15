"""Score both directions of a donor split on a fixed unsupervised projection."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score


def table(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str)


def measure(truth, calls, rare):
    if not calls.index.is_unique or set(calls.index) != set(truth.index):
        raise ValueError("Query identities disagree")
    calls = calls.loc[truth.index]
    accepted = calls != ""
    correct = truth == calls
    mask = truth.isin(rare)
    by_type = {}
    for label in sorted(truth.unique()):
        positive = truth == label
        tp = int((positive & correct).sum())
        by_type[label] = dict(total=int(positive.sum()), correct=tp, recall=tp / int(positive.sum()),
                              predicted=int((calls == label).sum()))
    rare_calls = calls.isin(rare)
    return dict(total=len(truth), correct=int(correct.sum()), wrong=int((accepted & ~correct).sum()),
                abstentions=int((~accepted).sum()), accuracy=float(correct.mean()),
                precision_on_calls=float(correct[accepted].mean()) if accepted.any() else None,
                macro_f1=f1_score(truth, calls, labels=sorted(by_type), average="macro"),
                rare_cells=int(mask.sum()), rare_hits=int((mask & correct).sum()),
                rare_predictions=int(rare_calls.sum()),
                rare_recall=float(correct[mask].mean()) if mask.any() else None,
                rare_macro_recall=float(np.mean([by_type[t]["recall"] for t in by_type if t in rare]))
                if mask.any() else None, per_type=by_type)


def compare(args, reference, name):
    truth = table(args.data / "truth.tsv").rename(columns={"id": "cell_id"})
    keys = ["batch_id", "cell_id"]
    joint = table(args.joint).set_index(keys, verify_integrity=True)
    labels = truth.set_index(keys, verify_integrity=True).label
    if set(joint.index) != set(labels.index):
        raise ValueError("Projection and annotation keys disagree")
    train = labels.xs(reference, level="batch_id", drop_level=False)
    test = labels.drop(train.index)
    query = test.index.unique("batch_id").item()
    freq = train.value_counts()
    rare = sorted(freq.index[freq * 100 <= len(train)].tolist())
    expected = test.droplevel("batch_id")
    metadata = args.out / (name + "-train.tsv")
    train.to_csv(metadata, sep="\t")
    scores = {"reference_counts": freq.to_dict(), "rare": rare, "query": query}
    for method in ("before", "after"):
        dest = args.out / (name + "-" + method)
        subprocess.run([getattr(args, method), "integrate", "--input", args.joint,
                        "--metadata", metadata, "--reference-batch", reference,
                        "--out-dir", dest], check=True)
        result = table(dest / "labels.tsv").set_index(keys, verify_integrity=True)
        if set(result.index) != set(labels.index) or not result.loc[train.index, "label"].equals(train):
            raise ValueError("Incorrect output keys or altered reference labels")
        scores[method] = measure(expected, result.xs(query).label, rare)
    if (args.out / (name + "-before/embeddings.tsv")).read_bytes() != (
            args.out / (name + "-after/embeddings.tsv")).read_bytes():
        raise ValueError("Correction changed during vote comparison")
    seurat = table(args.out / (name + "-r/predictions.tsv")).set_index("id", verify_integrity=True)
    scores["seurat"] = measure(expected, seurat.label, rare)
    return scores


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data", "joint", "before", "after", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    report = {ref: compare(args, ref, tag) for ref, tag in
              [("human1", "transfer"), ("human2", "transfer-reverse")]}
    (args.out / "transfer.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
