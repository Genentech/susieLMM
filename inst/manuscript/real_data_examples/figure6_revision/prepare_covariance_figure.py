#!/usr/bin/env python3
"""Rebuild Figure 6 aggregates from saved public-screen covariance mappings."""
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import sys


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def genes(value):
    return frozenset(re.findall(r"[A-Za-z0-9.-]+", value))


def credible_sets(value):
    sets = frozenset(genes(part) for part in re.findall(r"\(([^()]*)\)", value))
    assert bool(sets) == bool(value.strip()), value
    assert frozenset().union(*sets) == genes(value), value
    return sets


def main():
    assert os.environ.get("SLURM_JOB_ID"), "Submit through Slurm."
    source, destination = map(Path, sys.argv[1:])
    destination.mkdir(parents=True, exist_ok=True)
    mapping_path = source / "mappings.csv"
    rows = read_csv(mapping_path)
    assert len(rows) == 752 and len({r["response_name"] for r in rows}) == 752
    methods = {"susie_mean": "SuSiE", "lmm_mean_covariance": "susieLMM",
               "susie_pc": "PC-SuSiE", "RNA Fingerprinting (official)": "RNA Fingerprinting"}
    names = sorted({r["Drug"].strip() for r in rows})
    doses = [10, 100, 1000, 10000]
    assert len(names) == 188
    assert len({(r["Drug"].strip(), int(r["Dose (nM)"])) for r in rows}) == 752
    annotations = {}
    for name in names:
        records = [r for r in rows if r["Drug"].strip() == name]
        assert sorted(int(r["Dose (nM)"]) for r in records) == doses
        targets = [{s.strip().upper() for s in r["target"].split(",") if s.strip()}
                   for r in records]
        assert all(t == targets[0] for t in targets)
        annotations[name] = targets[0]
    pairs = list(itertools.combinations(names, 2))
    truth = [bool(annotations[a] & annotations[b]) for a, b in pairs]
    assert len(pairs) == 17578 and sum(truth) == 979
    saved = {r["method"]: r for r in read_csv(source / "target_retrieval.csv")
             if r["dose"] == "all"}
    metrics = []
    for method in methods:
        pooled = {name: set() for name in names}
        for row in rows:
            pooled[row["Drug"].strip()].update(genes(row[method]))
        predicted = [bool(pooled[a] & pooled[b]) for a, b in pairs]
        tp = sum(t and p for t, p in zip(truth, predicted))
        calls = sum(predicted)
        result = dict(method=method, dose="all", pairs=len(pairs),
                      annotated_positive=sum(truth), predicted_positive=calls,
                      true_positive=tp, precision=tp/calls, recall=tp/sum(truth))
        for key in ("pairs", "annotated_positive", "predicted_positive", "true_positive",
                    "precision", "recall"):
            assert abs(result[key] - float(saved[method][key])) < 1e-12, (method, key)
        metrics.append(result)
    write_csv(destination / "target_retrieval.csv", metrics)

    categories = ["No discovery", "Same credible sets", "Different credible sets",
                  "SuSiE only", "susieLMM only"]
    outcomes, disagreements = [], []
    for dose in doses:
        subset = [r for r in rows if int(r["Dose (nM)"]) == dose]
        counts = dict.fromkeys(categories, 0)
        for row in subset:
            susie, lmm = credible_sets(row["susie_mean"]), credible_sets(row["lmm_mean_covariance"])
            category = ("No discovery" if not susie and not lmm else
                        "SuSiE only" if not lmm else "susieLMM only" if not susie else
                        "Same credible sets" if susie == lmm else "Different credible sets")
            counts[category] += 1
        assert sum(counts.values()) == 188
        outcomes.extend(dict(dose=dose, outcome=c, n=counts[c], fraction=counts[c]/188)
                        for c in categories)
        n = sum(counts[c] for c in categories[2:])
        disagreements.append(dict(dose=dose, n=n, fraction=n/188))
    write_csv(destination / "descriptive_outcomes_by_dose.csv", outcomes)
    write_csv(destination / "descriptive_disagreement.csv", disagreements)

    recurrent = []
    for method, model in methods.items():
        for gene in ["TRA2B", "POLRMT", "TSEN2", "ATRIP", "MRPS14", "BAP1", "SUDS3", "BCR"]:
            hits = [r for r in rows if gene in genes(r[method])]
            hdac = sum("HDAC" in annotations[r["Drug"].strip()] for r in hits)
            if gene in ("BAP1", "SUDS3"):
                assert hdac == len(hits), (method, gene)
            recurrent.append(dict(method=method, model=model, gene=gene,
                                  n_conditions=len(hits), n_hdac_conditions=hdac,
                                  n_compounds=len({r["Drug"].strip() for r in hits}),
                                  n_pathway_labels=len({r["pathway"] for r in hits if r["pathway"]})))
    # The comparator mappings must reproduce the previously adopted aggregates.
    previous = read_csv(Path(__file__).parent / "summary/descriptive_recurrent_genes.csv")
    old = {(r["method"], r["gene"]): r for r in previous}
    for row in recurrent:
        if row["method"] != "lmm_mean_covariance":
            for key in ("n_conditions", "n_hdac_conditions", "n_compounds", "n_pathway_labels"):
                assert row[key] == int(old[row["method"], row["gene"]][key])
    write_csv(destination / "descriptive_recurrent_genes.csv", recurrent)
    provenance = dict(source_mappings=str(mapping_path.resolve()),
                      source_sha256=hashlib.sha256(mapping_path.read_bytes()).hexdigest(),
                      lmm_method="lmm_mean_covariance", slurm_job_id=os.environ["SLURM_JOB_ID"],
                      covariance="DMSO cov.shrink estimate divided by its mean diagonal",
                      checks="Recomputed all four precision/recall endpoints; matched saved counts; "
                             "recomputed dose outcomes and gene counts; verified all BAP1/SUDS3 "
                             "assignments have HDAC annotations; matched comparator gene counts.")
    (destination / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(dict(metrics=metrics, disagreements=disagreements,
                         lmm_gene_counts=[r for r in recurrent if r["method"] == "lmm_mean_covariance"]), indent=2))


if __name__ == "__main__":
    main()
