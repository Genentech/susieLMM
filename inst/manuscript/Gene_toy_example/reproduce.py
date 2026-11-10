#!/usr/bin/env python3
"""Submit simulations, then manuscript figures, in an isolated output directory."""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = "evaluation_20261022_v1"
FINE = "fine_grid_20261022_v1"


def submit(root, name, script, *args, dependency=None, array=None, memory=None):
    command = ["sbatch", "--parsable", "--account=aibt", "--qos=aibt",
               f"--output={root / 'logs' / (name + '-%A_%a.out')}"]
    if dependency:
        command.append(f"--dependency=afterok:{dependency}")
    if array:
        command.append(f"--array={array}")
    if memory:
        command.append(f"--mem={memory}")
    command += [str(script), *map(str, args)]
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    job = result.stdout.strip().split(";")[0]
    if not job.isdigit():
        raise RuntimeError(f"Unexpected sbatch response: {result.stdout}")
    entry = {"stage": name, "job": job, "command": command}
    with (root / "submitted_jobs.jsonl").open("a") as handle:
        handle.write(json.dumps(entry) + "\n")
    print(f"{name}: {job}", flush=True)
    return job


def jobs(root):
    if root.exists():
        raise SystemExit(f"Use a new output directory; already exists: {root}")
    root.mkdir(parents=True)
    (root / "logs").mkdir()
    # Freeze all workflow sources, but no pre-existing simulated data or fits.
    for source in ROOT.iterdir():
        if source.is_file() and source.suffix in (".py", ".R", ".sh", ".md"):
            shutil.copy2(source, root / source.name)
    shutil.copy2(ROOT / "requirements.txt", root / "requirements.txt")
    repo = ROOT.parents[2]
    for name in (BASE, FINE):
        run = root / "runs" / name
        for folder in ("code", "input", "chunks", "logs", "figures"):
            (run / folder).mkdir(parents=True, exist_ok=True)
        for source in root.iterdir():
            if source.is_file() and source.suffix in (".R", ".sh"):
                shutil.copy2(source, run / "code" / source.name)
        for name_r in ("susieLMM.R", "methods.R"):
            shutil.copy2(repo / "R" / name_r, run / "code" / name_r)
    sources = sorted(p for p in root.rglob("*") if p.is_file())
    (root / "source_sha256.txt").write_text("".join(
        hashlib.sha256(p.read_bytes()).hexdigest() + "  " + str(p.relative_to(root)) + "\n"
        for p in sources))
    (root / "reproduction_config.json").write_text(json.dumps({
        "baseline_seed": 42, "baseline_cells": 1000, "evaluation_seed": 20261023,
        "replicates_per_target": 200, "base_run": BASE, "fine_run": FINE,
        "main_methods": ["pearson", "susie"],
        "supplement_methods": ["pearson", "susie", "control_cov"]}, indent=2) + "\n")
    base = root / "runs" / BASE
    fine = root / "runs" / FINE
    runner = root / "reproduce_job.sh"
    baseline = submit(root, "baseline", runner, "baseline", root)
    prep = submit(root, "prepare", runner, "prepare", root, dependency=baseline)
    worker = submit(root, "workers", base / "code/perturb_job.sh", "worker", base, 100,
                    dependency=prep, array="1-600")
    aggregate = submit(root, "aggregate", base / "code/perturb_job.sh", "aggregate", base,
                       dependency=worker, memory="6G")
    prep_fine = submit(root, "fine_prepare", fine / "code/fine_grid_job.sh", "prepare", fine, base,
                       dependency=aggregate)
    worker_fine = submit(root, "fine_workers", fine / "code/fine_grid_job.sh", "worker", fine,
                         dependency=prep_fine, array="1-80")
    submit(root, "fine_aggregate", fine / "code/fine_grid_job.sh", "aggregate", fine, base,
           dependency=worker_fine, memory="6G")
    print(f"After jobs finish: python3 {ROOT / 'reproduce.py'} figures {root}")


def figures(root):
    for name in (BASE, FINE):
        for filename in ("AGGREGATED", "all_results.rds"):
            path = root / "runs" / name / filename
            if not path.is_file():
                raise SystemExit(f"Simulation jobs have not completed successfully: missing {path}")
    if not (root / "output/control_cells.csv").is_file():
        raise SystemExit("Missing generated baseline cells")
    script = root / "reproduce_job.sh"
    if not script.is_file():
        raise SystemExit("Missing frozen reproduction scripts; run the jobs command first")
    submit(root, "manuscript_figures", script, "figures", root)
    print(f"Outputs: {root / 'figure_parts'}\nHTML: {root / 'draft_figure_report.html'}")


def prepare_two_methods(root):
    source = root / "draft_figures/control_covariance"
    dest = root / "draft_figures/two_methods"
    with (source / "main_metrics.csv").open() as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        rows = [r for r in reader if r["method"] in ("pearson", "susie")]
    if len(rows) != 20:
        raise RuntimeError("Expected ten h values for each of Pearson and SuSiE")
    with (dest / "main_metrics.csv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    (dest / "third_method.txt").write_text("none\n")
    (dest / "DATA_READY").write_text("Exact subset of saved Pearson/SuSiE summaries.\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("jobs", "figures", "prepare-two-methods"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    {"jobs": jobs, "figures": figures, "prepare-two-methods": prepare_two_methods}[args.stage](root)
