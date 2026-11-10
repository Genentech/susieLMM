# Gene toy network: Main and Supplementary Figure 1

A 30-gene linear Gaussian structural equation model illustrates baseline
covariance and perturbation identification. The current Main C shows only
**Pearson and ordinary SuSiE**. Supplementary inference panels retain
**SuSiE + control covariance** as the third method; this is distinct from
native susieLMM. See [DRAFT_FIGURE_CAPTIONS.md](DRAFT_FIGURE_CAPTIONS.md) for
panel definitions and [EXPERIMENT.md](EXPERIMENT.md) for the simulation protocol.

Reviewed figures are in `../figure_parts/`:

- `Gene_toy_main.pdf` and `Gene_toy_main.png`: A network cartoon; B known Σ and
  25/50/100-cell estimates; C false discoveries among calibrated target calls.
- `Gene_toy_supplement.pdf` and `Gene_toy_supplement.png`: A baseline variation;
  B additive intervention; C correct calls and null credible sets; D a 3×3
  target-recovery grid.

Main C's denominator is all target calls on a fixed 6:1 perturbed:null mix.
The 5% calibration target concerns calls on null queries, not target-call FDR.
“Network-driven gene–gene correlation” labels the variance-mixture parameter h,
not a measured pairwise correlation. No manuscript prose or adopted figures
are replaced by this addition.

## Full reproduction: two commands

Run from the root of this checkout. First submit simulations into a new directory:

```bash
python3 inst/manuscript/Gene_toy_example/reproduce.py jobs inst/manuscript/Gene_toy_example/runs/reproduction_v1
```

After those jobs finish successfully, submit figure/report generation:

```bash
python3 inst/manuscript/Gene_toy_example/reproduce.py figures inst/manuscript/Gene_toy_example/runs/reproduction_v1
```

Both commands return after submission. All jobs use account/QoS **aibt/aibt**.
The first command freezes source files with hashes and submits seven dependent
stages: baseline, original preparation, original workers, original aggregation,
fine-grid preparation, fine-grid workers, and fine-grid aggregation. Arrays have
600 and 80 tasks, without concurrency caps. Baseline uses 1,000 cells and seed
42; evaluation uses seed 20261023 and 200 replicates per target. The original
three-h, three-signal-strength, eight-method evaluation is retained for exact
protocol reproduction, followed by the ten-point h grid for the three plotted
methods. Full runs can be substantial; no existing simulated data are needed.

The second command requires completed simulations and generates
`figure_parts/Gene_toy_main.{pdf,png}` and
`figure_parts/Gene_toy_supplement.{pdf,png}` **inside the new run directory**,
plus `draft_figure_report.html`. It does not overwrite the checked-in figure
parts. `submitted_jobs.jsonl` records job IDs and commands; logs, fit objects,
metrics, configuration and source hashes remain in the run directory.
`FIGURES_COMPLETE` marks successful figure and report generation.

## Quick reproduction from included plotting inputs

To regenerate just the accepted figures without refitting models:

```bash
sbatch inst/manuscript/Gene_toy_example/render_saved_job.sh inst/manuscript/Gene_toy_example/outputs/render_v1
```

This verifies the checksums of the included baseline matrices/cells and
aggregate plotting tables, then writes both figures and the offline HTML
report into the new output directory. There is no runtime dependency on the
original `susielmm` checkout or its saved RDS objects for this route.

Outside the cluster, with the Python dependencies installed, the same renderer is:

```bash
python3 inst/manuscript/Gene_toy_example/render_saved.py /path/to/new-output
```

New figures are never automatically adopted into `../figure_parts/`; review
and copy the named outputs there when an intentional update is wanted.

## Environment and provenance

Python dependencies are in `requirements.txt`. Full simulation additionally
requires Slurm, the CEDAR `CEDAR/2024.04` and
`R/cedar_r4.5_bioc3.22-release` modules, `susieR` **0.16.6**, and `corpcor`.
No software is installed by these launchers. R uses its normal library paths;
set `GENE_NETWORK_RLIB` before submission to supply a specific installed library.
`PYTHON` may select a Python executable. The package implementations in this
checkout's `R/susieLMM.R` and `R/methods.R` are frozen into each full run.
Reference R environment details are in `reference_sessionInfo.txt` and
`reference_versions.txt`; new simulations record their own versions.

`SOURCE_PROVENANCE.json` records original workflow/figure hashes and frozen
plotting-input hashes. The source workflow was uncommitted; its Git HEAD alone
is not sufficient to identify it. The per-file hashes are the provenance.
Transferred figures preserve their exact original bytes. Font/library versions
can affect pixel output, and regenerated PDFs can differ in creation metadata.
`VERIFICATION.json` records the transfer and regeneration checks. Large fit
objects, generated reports, logs and runs remain Git-ignored.

Validation job **23791875** regenerated both PNGs byte-identically from this
location. Copied PDFs/PNGs match the original bytes; metric tables and embedded
HTML links passed checks. Full simulation arrays were not rerun during this
transfer. The seven-stage submission plan was checked with a mocked scheduler.
