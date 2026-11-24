# Manuscript reproduction

This directory tracks the current manuscript, its six main figures, five
supplementary figures, and the source code and aggregate inputs needed to
reproduce them. Exploratory analyses, old figure layouts, draft notes, and
raw run outputs remain local and ignored. The manuscript-level `.gitignore`
lists the retained files explicitly; add new paper inputs there when needed.

Render the adopted six main figures and covariance-misspecification supplement
from the checked-in aggregate inputs with:

```sh
sbatch inst/manuscript/render/render_job.sh
```

Run this command from the repository root. It writes to a fresh scratch directory
and leaves the checked-in PDFs unchanged. See [render/README.md](render/README.md)
for input provenance, dependencies, and the distinction between rendering saved
aggregates and refitting the analyses. No archived scratch files are needed for
this rendering command.

Run computation and TeX compilation in Slurm with account and QoS
`fdfm_caris_ben`. The project R environment is
`CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release`.

| Output | Source or launcher | Input |
|---|---|---|
| Figure 1 | `render/Figure1.tex`, `render/figure1_panels.R`, `render/figure1_heatmap.R` | Illustrative network, full 48-gene Replogle NTC correlations, regression schematic and original native PIP panels |
| Figure 2 | `simulations/fig2.R` | `simulations/figure2/summary.csv` and `render/inputs/figure2/` cartoon matrices |
| Figure 3 | `render/figure3.R` and `simulations/figure3/pc_comparison/plot.R` | `render/inputs/figure3/summary.csv` |
| Figure 4 | `simulations/fig4.R` | Set `FIGURE4_SUMMARY` to `simulations/figure4/summary.csv` |
| Figure 5 | `render/figure5.R` | `render/inputs/figure5/` aggregate densities and Top-K curves |
| Figure 6 | `real_data_examples/figure6_revision/plot_three_panel.R` | `render/inputs/figure6/` covariance aggregates |
| Five-drug supplement | `real_data_examples/figure6_revision/plot_five_drugs.R` | `real_data_examples/figure6_revision/summary/` |
| Covariance validation supplement | `real_data_examples/covariance_validation/plot_unshrunk.R` | Saved covariance estimates from the workflow in that directory |
| Covariance misspecification supplement | `simulations/covariance_misspecification/plot.R` | `simulations/covariance_misspecification/summary.csv` |
| Jost/chemical correlation supplements | `real_data_examples/plot_control_correlations.R` | Original processed RDS containing `Sigma`, `jost` or `chemical`, and output PDF path |

Paths are relative to this directory. The current documents reference eleven
PDF assets. Frozen vector inputs and previously merged figure parts are also
retained; new PNG previews and compiled manuscript PDFs remain local.
Simulation workers, launchers, and aggregation code are in `simulations/figure2/`
through `figure4/`. Real-data input and fitting requirements are documented in
the corresponding workflow READMEs. The chemical covariance-input comparison
is retained because its results appear in the supplement.

The adopted Figure 1 is the five-panel layout approved on 2026-10-23: an
illustrative signed regulatory network (A), the full 48-gene Replogle NTC
heatmap (B), a sparse-regression schematic with covariance equations (C), and
the original native SuSiE/susieLMM PIP plots (D,E). The original PIP points,
axes and credible-set markings are preserved as vector content without
refitting. The original archived render recipe is `code/render_job.sh` under
`/cv/scratch/u/chub9/susielmm/figure1_fivepanel_20261023/revision4/`;
the adopted output is `figures/Figure1_fivepanel.pdf` (job 23843204).

The parent archive preserves Jake's frozen 48-gene inputs from merged commit
`ee3cb4e`, the exact original heatmap reproduction, and an independent raw-count
reconstruction using DS000019892 version 1, K562_gwps. The reconstructed
correlations agree with the frozen matrix at r=0.9999985 across off-diagonal
entries (maximum absolute difference 0.00227); see `REPRODUCTION.txt` and
`audit/`. Panel B uses the frozen values, with revised typography. Panel A's
inhibitory links are illustrative and are not inferred from B. The simulation
in D/E is a separate example. No cell-level data are included in Git.

The earlier three-panel layout and original PIP assets remain archived at
`/cv/scratch/u/chub9/susielmm/figure1_revision_20261019/`.
`simulations/fig1.R` remains the underlying simulation, but rerunning it
directly overwrites the adopted layout and does not exactly reproduce the
older PDF's low-PIP susieLMM background; see that archive's
`REPRODUCTION_NOTE.txt`. The pre-adoption manuscript and Figure 1 are saved at
`/cv/scratch/u/chub9/susielmm/figure1_adoption_20261023/before/`.

The adopted Figure 2 is the cartoon layout restored on 2026-11-13 to match
the user's reference: Identity/Block/Erdos-Renyi/Autoregressive heatmaps, a vertical
correlation legend between Block and Erdos-Renyi, and four method curves. Its x-axis reads
`structured variance (sigma_g^2)`. The original render/build archive is
`/cv/scratch/u/chub9/susielmm/figure2_labels_20261124/`; use the portable
`render/render_job.sh` above for this checkout.
This November 24 revision expands ER and AR1 to their full names; it preserves
the November 13 layout and all plotted values. The manuscript references
`figures/Figure2.pdf`. The frozen inputs and original October 26 revision3 layout are retained;
all curve values and cartoon matrices match that version exactly. The
five-method Figure 2 used on November 11 was the wrong layout for the
requested edit and is superseded. Do not use the older November 11 combined
render recipe to overwrite this restored figure.

The adopted Figure 5 uses `standardize=FALSE` for all three methods. Its
one-off refit scripts (`workflow_archive/`), frozen executed code (`code/`),
and results are preserved outside Git at
`/cv/scratch/u/chub9/susielmm/jost_unstandardized_20261001/`.
The retained historical Jost scripts predate this matched-scaling refit.

The 2026-11-11 label revision replots Figure 5 directly from that run's
`summary/maximum_pip_density.csv` and `summary/top_k_accuracy.csv`, without
refitting. Its plot source is
`/cv/scratch/u/chub9/susielmm/figure_labels_20261111/code/figure5.R`;
`code/render_job.sh` in the same archive records the November 11 build but
is superseded for Figure 2 by the restoration recipe above.
Figure 5 now labels the Jost control and perturbed-cell
queries against Replogle fingerprints and states each panel's expected
outcome. The archive also preserves the preceding figures and source files.
Its `code/figures23.R` renders five-method Figures 2--3 from saved aggregate
summaries; only its Figure 3 output remains adopted, preserving PC-SuSiE. The standalone
`simulations/fig2.R` now reproduces the adopted cartoon layout.
`simulations/fig3.R` still reproduces an earlier four-method version; use
`render/figure3.R` for the adopted five-method Figure 3.

From the repository root, build both documents with:

```sh
sbatch inst/manuscript/compile_job.sh
```

Builds run in scratch and copy `main.pdf` and `supp.pdf` here as ignored local
outputs. Raw data, individual-cell diagnostics, fitted objects, and logs are
excluded from Git. Aggregate snapshots support figure regeneration without
refitting; full real-data reproduction requires the external inputs and
package versions specified by the workflows.
