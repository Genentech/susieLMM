"""Drug-pair annotation metrics used in the manuscript and supplement."""
import csv
import re

import numpy as np


def read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    if rows:
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def tokens(value):
    return {x.strip().lower() for x in value.split(",") if x.strip()}


def genes(value):
    return set(re.findall(r"[A-Za-z0-9.-]+", value)) if value else set()


def average_precision(truth, score, weight=None):
    weight = np.ones(len(truth)) if weight is None else weight
    order = np.argsort(-score, kind="stable")
    ends = np.r_[np.flatnonzero(np.diff(score[order]) != 0), len(order) - 1]
    tp = np.cumsum(weight[order] * truth[order])[ends]
    denom = np.cumsum(weight[order])[ends]
    total = np.sum(weight * truth)
    if total == 0:
        return float("nan")
    return float(np.sum(np.diff(np.r_[0, tp]) / total *
                        np.divide(tp, denom, out=np.zeros_like(tp), where=denom > 0)))


def metrics(truth, shared, score, weight=None):
    weight = np.ones(len(truth)) if weight is None else weight
    predicted = shared > 0
    tp = float(np.sum(weight * truth * predicted))
    calls = float(np.sum(weight * predicted))
    positives = float(np.sum(weight * truth))
    precision = tp / calls if calls else 0.0
    recall = tp / positives if positives else float("nan")
    return dict(pairs=float(np.sum(weight)), annotated_positive=positives,
                predicted_positive=calls, true_positive=tp, precision=precision,
                recall=recall, f1=2 * tp / (calls + positives) if calls + positives else 0,
                average_precision=average_precision(truth, score, weight))
