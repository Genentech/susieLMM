# Render the adopted manuscript figures

From the repository root, submit:

```sh
sbatch inst/manuscript/render/render_job.sh
```

The job renders Figures 1--6 and the covariance-misspecification supplement
without refitting any model or accessing raw expression data. It checks the
input hashes first and writes PDFs, PNG previews, and session information to
`/cv/scratch/u/$USER/susielmm/manuscript_figures_$SLURM_JOB_ID`. Override this with
`MANUSCRIPT_FIGURE_OUTPUT`, which must name an empty output directory. Set
`SUSIELMM_REPO_DIR` when submitting from outside the repository root.
Checked-in figure PDFs are never overwritten by this job.

The launcher uses `CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release`, with ggplot2,
grid, gtable, patchwork, ggrepel, scales, dplyr and tidyr, plus pdflatex
(standalone, TikZ, graphicx and Helvetica) and Poppler. On another system,
load equivalent dependencies and run the commands in the launcher within
the local scheduler allocation. Source simulations and analysis workflows
remain in `../simulations/` and `../real_data_examples/`; their full refits
have separate data and historical package-version requirements.

| Figure | Inputs and provenance |
|---|---|
| 1 | Illustrative 30-node network, frozen 48-gene Replogle K562 NTC correlations, and the original simulated PIP panels as vector PDF content. Layout and typography reproduce the adopted October 23 revision4. |
| 2 | `../simulations/figure2/summary.csv` contains the four-method, 100-replicate simulation aggregates. Four ten-gene covariance cartoons are frozen from replicate 1, first module, seed 1 of `../simulations/figure2/worker.R`. Layout matches October 26 revision3, with November axis/model-name edits. |
| 3 | Five-method, 100-replicate aggregate comparison, including PC-SuSiE. The four-method `../simulations/fig3.R` is an older layout and is not used here. |
| 4 | `../simulations/figure4/summary.csv` contains the adopted shrinkage-covariance simulation aggregates. This supersedes the former true-covariance snapshot. The renderer checks the retained method-specific replicate counts. |
| 5 | Density coordinates and Top-K accuracy curves from the October 1 matched-scaling analysis, using `standardize=FALSE` for all methods, with November 11 labels. These are summaries across cells, not per-cell PIPs or ranks. |
| 6 | Drug-pair retrieval metrics, dose outcome counts, and recurrent-fingerprint counts from the adopted covariance analysis of the public sci-Plex screen. These supersede the earlier correlation-based main-figure aggregates in `../real_data_examples/figure6_revision/summary/`. |
| Covariance misspecification supplement | `../simulations/covariance_misspecification/summary.csv`, with 100 replicates per condition. Its simulation and aggregation scripts are retained alongside the table. |

`input_provenance.json` records the original archive paths and hashes of the
imported sources. Those paths document provenance; rendering does not access
them. Imported Figure 6 CSV line endings are normalized to LF; their field
values are unchanged. `input_checksums.sha256` records the portable input paths relative to
the manuscript directory. Figure 1's heatmap also retains its original input
manifest and public-study provenance.

Figure 1's D/E panels reuse the archived simulation PDF to preserve the exact
adopted plotted points. This is a deliberate vector-composition input, not a
claim that rerunning `../simulations/fig1.R` produces bitwise-identical fits.
The network and schematic panels are redrawn, and the heatmap is rebuilt
from its aggregate correlation matrix. PDF creation metadata may differ
between otherwise identical renders.

The other supplementary figures retain their existing reproduction workflows
listed in `../README.md`. Rebuilding their underlying covariance estimates
requires the original external inputs; this launcher does not refit them.
No patient data, cell identifiers, individual-cell profiles, fitted objects,
or CARIS results are included in these plotting inputs.
