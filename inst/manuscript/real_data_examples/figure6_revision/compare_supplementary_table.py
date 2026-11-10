#!/usr/bin/env python3
"""Compare published-table assignments and isolate saved preprocessing steps."""
import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

assert os.environ.get("SLURM_JOB_ID"), "Run inside a scheduler allocation"
old_path, new_path, root, output = map(Path, sys.argv[1:])

def read(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    result = {(r["Drug"].strip(), int(r["Dose (nM)"])): r for r in rows}
    assert len(result) == len(rows) == 752
    return result

def sets(s):
    if not s:
        return ()
    groups = s.split("; ")
    assert all(g.startswith("(") and g.endswith(")") for g in groups)
    return tuple(sorted(tuple(sorted(g[1:-1].split(" | "))) for g in groups))

def genes(s):
    return {g for cs in s for g in cs}

old, new = read(old_path), read(new_path)
mapping = read(root / "figure6_revision_20260911/summary/mappings.csv")
intermediate = read(root / "chemical_pc_comparison/full_sct_raw/summary/all_drug_mappings_full_sct_raw.csv")
assert old.keys() == new.keys() == mapping.keys() == intermediate.keys()
details = []
report = {}
for method, raw, scaled, centered in [
    ("SuSiE", "susie_raw_unscaled", "susie_raw_scaled", "susie_mean"),
    ("susieLMM", "lmm_raw", "lmm_raw", "lmm_mean"),
]:
    column = method + " Discoveries"
    counts = Counter()
    transitions = Counter()
    old_compounds, new_compounds = set(), set()
    recurrent = {}
    for key in old:
        a, b = sets(old[key][column]), sets(new[key][column])
        raw_cs = sets(mapping[key][raw])
        scaled_cs = sets(mapping[key][scaled])
        restricted = sets(intermediate[key][method + " (restricted-gene SCT sensitivity)"])
        full = sets(intermediate[key][method + " (raw)"])
        assert b == sets(mapping[key][centered])
        ga, gb = genes(a), genes(b)
        status = ("unchanged" if a == b else "lost_all_discoveries" if not b
                  else "gained_first_discovery" if not a else "changed_nonempty_sets")
        counts[status] += 1
        counts["old_mapped_conditions"] += bool(a)
        counts["new_mapped_conditions"] += bool(b)
        counts["old_groups"] += len(a)
        counts["new_groups"] += len(b)
        counts["old_gene_condition_assignments"] += len(ga)
        counts["new_gene_condition_assignments"] += len(gb)
        counts["retained_gene_condition_assignments"] += len(ga & gb)
        counts["lost_gene_condition_assignments"] += len(ga - gb)
        counts["gained_gene_condition_assignments"] += len(gb - ga)
        counts["changed_grouping_only"] += a != b and ga == gb
        if a:
            old_compounds.add(key[0])
        if b:
            new_compounds.add(key[0])
        transitions["old_to_reconstructed_restricted_sct"] += a != restricted
        transitions["restricted_to_full_sct"] += restricted != full
        transitions["old_to_full_sct"] += a != full
        transitions["full_sct_to_latest_raw_scaled"] += full != scaled_cs
        transitions["latest_raw_scaled_to_unscaled"] += scaled_cs != raw_cs
        transitions["old_to_latest_raw_unscaled"] += a != raw_cs
        transitions["latest_raw_unscaled_to_mean_centered"] += raw_cs != b
        transitions["changed_from_old_also_changed_by_mean_centering"] += a != b and raw_cs != b
        if a != b:
            details.append({"Method": method, "Drug": old[key]["Drug"],
                "Dose (nM)": key[1], "Change": status,
                "Previous discoveries": old[key][column], "Updated discoveries": new[key][column],
                "Lost genes": " | ".join(sorted(ga - gb)),
                "Gained genes": " | ".join(sorted(gb - ga)),
                "Same gene union": ga == gb})
    counts["old_mapped_compounds"] = len(old_compounds)
    counts["new_mapped_compounds"] = len(new_compounds)
    for gene in ("TRA2B", "POLRMT", "TSEN2", "ATRIP", "MRPS14", "BAP1", "SUDS3", "BCR"):
        recurrent[gene] = [sum(gene in genes(sets(table[k][column])) for k in old)
                           for table in (old, new)]
    report[method] = {"counts": dict(counts), "saved_step_differences": dict(transitions),
                      "gene_recurrence_old_new": recurrent}

with output.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(details[0]))
    writer.writeheader()
    writer.writerows(details)
output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
