#!/usr/bin/env python3
"""Audit saved public sci-Plex mappings; run through Slurm, no model refits.

Drug-pair annotation retrieval is a proxy, not drug-target accuracy or FDR.
All sensitivity endpoints are reported; no threshold is selected for deployment.
"""
import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path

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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mapping")
    parser.add_argument("output")
    parser.add_argument("--sensitivity")
    parser.add_argument("--diagnostics")
    args = parser.parse_args()
    if not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("Run this analysis inside a Slurm allocation.")
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    methods = ["SuSiE (raw)", "RNA Fingerprinting (official)", "susieLMM (raw)"]
    rows = read_csv(args.mapping)
    assert len(rows) == 752 and len({r['response_name'] for r in rows}) == 752
    names = sorted({r['Drug'].strip() for r in rows})
    assert len(names) == 188
    annotations = {}
    for name in names:
        records = [r for r in rows if r['Drug'].strip() == name]
        assert len(records) == 4
        assert len({(r['target'], r['pathway']) for r in records}) == 1
        annotations[name] = (records[0]['target'], records[0]['pathway'])
    targets = [tokens(annotations[n][0]) for n in names]
    pathways = [tokens(annotations[n][1]) for n in names]
    ii, jj = np.triu_indices(len(names), 1)
    truth = np.array([bool(targets[i] & targets[j]) for i, j in zip(ii, jj)])
    exact = np.array([annotations[names[i]][0] == annotations[names[j]][0]
                      for i, j in zip(ii, jj)])
    pathway_truth = np.array([bool(pathways[i] & pathways[j]) for i, j in zip(ii, jj)])
    assert len(truth) == 17578 and truth.sum() == 979
    assert average_precision(np.array([True, False]), np.zeros(2)) == 0.5
    by_method = {}
    all_metrics, definitions, curves, class_rows, macro_rows = [], [], [], [], []

    def evaluate(dataset, records, method_list, dose=None):
        for method in method_list:
            gene_sets = {name: set() for name in names}
            cs_sizes = []
            for row in records:
                if dose is None or str(row['Dose (nM)']) == dose:
                    gene_sets[row['Drug'].strip()].update(genes(row[method]))
                    cs_sizes.extend(len(genes(x)) for x in row[method].split(';') if x)
            sets = [gene_sets[name] for name in names]
            shared = np.array([len(sets[i] & sets[j]) for i, j in zip(ii, jj)])
            union = np.array([len(sets[i] | sets[j]) for i, j in zip(ii, jj)])
            score = np.divide(shared, union, out=np.zeros(len(shared)), where=union > 0)
            result = dict(dataset=dataset, method=method, dose=dose or 'all',
                          drugs_mapped=sum(bool(x) for x in sets),
                          mean_cs_size=float(np.mean(cs_sizes)) if cs_sizes else 0,
                          median_cs_size=float(np.median(cs_sizes)) if cs_sizes else 0,
                          **metrics(truth, shared, score))
            all_metrics.append(result)
            if dataset != 'primary' or dose is not None:
                continue
            by_method[method] = (shared, score, sets)
            for truth_name, label in [('exact_target_string', exact),
                                      ('overlapping_target_tokens', truth)]:
                definitions.append(dict(method=method, annotation=truth_name,
                    unit='unique_drug_pair', **metrics(label, shared, score)))
                repeated = metrics(label, shared, score, shared.astype(float))
                # This selected-only universe defines concordance, not recall/AP.
                for key in ['recall', 'f1', 'average_precision']:
                    repeated[key] = ''
                definitions.append(dict(method=method, annotation=truth_name,
                    unit='drug_pair_repeated_per_shared_gene', **repeated))
            # Thresholds are descriptive PR curves, not optimized operating points.
            for threshold in sorted(set(score[score > 0]), reverse=True):
                pred = score >= threshold
                curves.append(dict(method=method, threshold=float(threshold),
                    predictions=int(pred.sum()), tp=int(np.sum(pred & truth)),
                    precision=float(np.mean(truth[pred])),
                    recall=float(np.sum(pred & truth) / truth.sum())))
            # Each query drug with an annotated peer has equal weight.
            per_drug = []
            for i, name in enumerate(names):
                mask = (ii == i) | (jj == i)
                if not np.any(truth[mask]):
                    continue
                per_drug.append(metrics(truth[mask], shared[mask], score[mask]))
            macro_rows.append(dict(method=method, eligible_queries=len(per_drug),
                **{key: float(np.mean([r[key] for r in per_drug]))
                   for key in ['precision', 'recall', 'average_precision']}))
            # All pathway exclusions, without choosing a favorable exclusion.
            for pathway in sorted(set().union(*pathways)):
                retain = np.array([pathway not in x for x in pathways])
                mask = retain[ii] & retain[jj]
                class_rows.append(dict(method=method, excluded_pathway=pathway,
                    drugs_remaining=int(retain.sum()),
                    **metrics(truth[mask], shared[mask], score[mask])))
            all_metrics.append(dict(dataset='pathway_annotation_sensitivity',
                method=method, dose='all', drugs_mapped=result['drugs_mapped'],
                mean_cs_size=result['mean_cs_size'], median_cs_size=result['median_cs_size'],
                **metrics(pathway_truth, shared, score)))

    evaluate('primary', rows, methods)
    for dose in ['10', '100', '1000', '10000']:
        evaluate('primary', rows, methods, dose)
    if 'SuSiE (30-control-PC residual)' in rows[0]:
        evaluate('restricted_SCT_PC_sensitivity', rows, ['SuSiE (30-control-PC residual)'])
    if args.sensitivity:
        sensitivity = read_csv(args.sensitivity)
        assert {r['response_name'] for r in sensitivity} == {r['response_name'] for r in rows}
        assert all(annotations[r['Drug'].strip()] == (r['target'], r['pathway'])
                   for r in sensitivity)
        evaluate('3000_gene_sensitivity', sensitivity, methods)

    overlap = []
    for a in methods:
        for b in methods:
            if a == b:
                continue
            sa, _, ga = by_method[a]
            sb, _, gb = by_method[b]
            pred = (sa > 0) & (sb == 0)
            new_drugs = np.array([bool(x) and not bool(y) for x, y in zip(ga, gb)])
            new_mask = pred & (new_drugs[ii] | new_drugs[jj])
            overlap.append(dict(method=a, relative_to=b,
                unique_predicted_pairs=int(pred.sum()), unique_true_pairs=int(np.sum(pred & truth)),
                unique_pair_precision=float(np.mean(truth[pred])) if np.any(pred) else 0,
                newly_mapped_drugs=int(new_drugs.sum()),
                new_drug_predicted_pairs=int(new_mask.sum()),
                new_drug_true_pairs=int(np.sum(new_mask & truth))))

    # Resample compounds, jointly for all methods. Keep distinct original pairs:
    # each pair's weight is the product of its two compound multiplicities.
    # This is a descriptive node-bootstrap, not independent-pair binomial inference.
    rng = np.random.default_rng(20260911)
    boot = []
    for rep in range(1000):
        counts = rng.multinomial(len(names), np.ones(len(names)) / len(names))
        weight = (counts[ii] * counts[jj]).astype(float)
        vals = {method: metrics(truth, *by_method[method][:2], weight)
                for method in methods}
        for comparator in methods[:2]:
            for metric in ['precision', 'recall', 'average_precision']:
                boot.append(dict(rep=rep, comparator=comparator, metric=metric,
                    difference=vals[methods[2]][metric] - vals[comparator][metric]))
    intervals = []
    for comparator in methods[:2]:
        for metric in ['precision', 'recall', 'average_precision']:
            values = [b['difference'] for b in boot
                      if b['comparator'] == comparator and b['metric'] == metric]
            base = metrics(truth, *by_method[methods[2]][:2])[metric]
            other = metrics(truth, *by_method[comparator][:2])[metric]
            intervals.append(dict(comparison='susieLMM minus ' + comparator,
                metric=metric, difference=base-other,
                bootstrap_p025=float(np.quantile(values, .025)),
                bootstrap_p975=float(np.quantile(values, .975))))

    for filename, values in [('metrics.csv', all_metrics), ('metric_definitions.csv', definitions),
                             ('pr_curves.csv', curves), ('macro_query_metrics.csv', macro_rows),
                             ('leave_pathway_out.csv', class_rows), ('incremental_pairs.csv', overlap),
                             ('paired_compound_bootstrap.csv', intervals)]:
        write_csv(out / filename, values)
    operating_points = []
    for method in methods:
        method_curve = [r for r in curves if r['method'] == method]
        for reference in methods:
            target_recall = metrics(truth, *by_method[reference][:2])['recall']
            eligible = [r for r in method_curve if r['recall'] >= target_recall]
            if eligible:
                # Highest threshold that attains reference recall; preserve ties.
                selected = eligible[0]
                operating_points.append(dict(method=method, reference=reference,
                    reference_recall=target_recall, **{k: v for k, v in selected.items()
                                                     if k != 'method'}))
    write_csv(out / 'recall_matched_thresholds.csv', operating_points)
    if args.diagnostics:
        diagnostic_rows = read_csv(args.diagnostics)
        ratios = np.array([float(r['susieLMM_sigma_g2']) / float(r['susieLMM_sigma2'])
                           for r in diagnostic_rows])
        diagnostic_summary = dict(n=len(ratios), at_upper_ratio_1e6=int(np.sum(ratios >= .99e6)),
            ratio_quantiles=np.quantile(ratios, [0, .25, .5, .75, 1]).tolist(),
            all_susie_converged=all(r['susie_converged'] == 'TRUE' for r in diagnostic_rows),
            all_lmm_converged=all(r['susieLMM_converged'] == 'TRUE' for r in diagnostic_rows))
        (out / 'variance_diagnostics.json').write_text(json.dumps(diagnostic_summary, indent=2))
    provenance = dict(job=os.environ['SLURM_JOB_ID'], seed=20260911, bootstrap_replicates=1000,
        inputs={path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                for path in [args.mapping, args.sensitivity, args.diagnostics] if path},
        annotation_note='Target-token overlap is a proxy; disagreement is not biological false discovery.',
        pc_note='Existing PC-only arm uses restricted-gene SCT, not matched full-object SCT.',
        bootstrap_note='Compound multiplicity weights, distinct original pairs; exploratory uncertainty.')
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2))
    print(json.dumps([r for r in all_metrics if r['dose'] == 'all'], indent=2), flush=True)


if __name__ == '__main__':
    main()
