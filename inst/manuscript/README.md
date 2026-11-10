# Manuscript reproduction

This directory tracks the current manuscript, its six main figures, four
supplementary figures, and the source code and aggregate inputs needed to
reproduce them. Exploratory analyses, old figure layouts, draft notes, and
raw run outputs remain local and ignored. The manuscript-level `.gitignore`
lists the retained files explicitly; add new paper inputs there when needed.

Run computation and TeX compilation in Slurm with account and QoS
`fdfm_caris_ben`. The project R environment is
`CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release`.

| Output | Source or launcher | Input |
|---|---|---|
| Figure 1 | `simulations/fig1.R` | One simulated replicate |
| Figure 2 | `simulations/fig2.R` | `simulations/figure2/summary.csv` |
| Figure 3 | `simulations/fig3.R` | `simulations/figure3/summary.csv` |
| Figure 4 | `simulations/fig4.R` | Set `FIGURE4_SUMMARY` to `simulations/figure4/summary.csv` |
| Figure 5 | Archived refit scripts (see below) | Saved Jost inputs and PC responses; refitted SuSiE/PC-SuSiE with `standardize=FALSE`, accepted covariance-susieLMM results |
| Figure 6 and five-drug supplement | `real_data_examples/figure6_revision/adopt_figure_job.sh` | `figure6_revision/summary/` |
| Covariance validation supplement | `real_data_examples/covariance_validation/plot_unshrunk.R` | Saved covariance estimates from the workflow in that directory |
| Jost/chemical correlation supplements | `real_data_examples/plot_control_correlations.R` | Original processed RDS containing `Sigma`, `jost` or `chemical`, and output PDF path |

Paths are relative to this directory. Only the ten PDF assets referenced by
`main.tex` and `supp.tex` are tracked; PNG previews remain local.
Simulation workers, launchers, and aggregation code are in `simulations/figure2/`
through `figure4/`. Real-data input and fitting requirements are documented in
the corresponding workflow READMEs. The chemical covariance-input comparison
is retained because its results appear in the supplement.

The adopted Figure 5 uses `standardize=FALSE` for all three methods. Its
one-off refit scripts (`workflow_archive/`), frozen executed code (`code/`),
and results are preserved outside Git at
`/cv/scratch/u/chub9/susielmm/jost_unstandardized_20261001/`.
The retained historical Jost scripts predate this matched-scaling refit.

From the repository root, build both documents with:

```sh
sbatch inst/manuscript/compile_job.sh
```

Builds run in scratch and copy `main.pdf` and `supp.pdf` here as ignored local
outputs. Raw data, individual-cell diagnostics, fitted objects, and logs are
excluded from Git. Aggregate snapshots support figure regeneration without
refitting; full real-data reproduction requires the external inputs and
package versions specified by the workflows.
