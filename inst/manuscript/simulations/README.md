# Manuscript simulation entry points

The numbered scripts in this directory match the numbered figures in
`inst/manuscript/main.tex`:

| Script | Output | Workflow/data |
|---|---|---|
| `fig1.R` | `figures/Figure1.pdf` | motivating paired replicate |
| `fig2.R` | `figures/Figure2.pdf` | `figure2/summary.csv` |
| `fig3.R` | `figures/Figure3.pdf` | `figure3/summary.csv` |
| `fig4.R` | `figures/Figure4.pdf` | `figure4/summary.csv` via `FIGURE4_SUMMARY` |

Each script resolves the repository root from its own path, so it can be run
from any working directory. Simulation workers, Slurm launchers, aggregation
code, and workflow-specific documentation live in the matching `figureN/`
subdirectory.
