# Supplementary manuscript revision, 2026-09-29

`render.R` reads the saved covariance matrices used in the adopted Jost and
sci-Plex fits. It does not estimate new matrices or refit models. Both input
matrices have mean diagonal one. Each heatmap uses 1,500 genes sampled with
seed 42, complete-linkage clustering with Euclidean distance on the sampled
covariance rows, and a common order for rows and columns. Values are clipped
only for color display, at +/-0.1 (Jost) and +/-0.02 (sci-Plex).

The script also extracts the five previously highlighted drug-fingerprint
PIPs from the adopted SuSiE and susieLMM fits, checking response identities
and susieLMM convergence. The old figures remain available under their
original filenames.

Run on the cluster:

```bash
sbatch inst/manuscript/real_data_examples/supplement_revision/render_job.sh
```

Successful render job: **22608319**. Outputs in `inst/manuscript/figures/`:

- `gwps_covariance.pdf` and `.png`
- `chemical_covariance.pdf` and `.png`
- `chemical_5drugs_covariance.pdf` and `.png`

Selected genes, heatmap diagnostics, PIP values, and session information are
saved in `/cv/scratch/u/chub9/susielmm/supplement_revision_20260929/summary/`.
Both matrices passed symmetry, finiteness (plotted entries), and mean-diagonal
checks. Display clipping affects 0.085% and 0.020% of plotted off-diagonal
entries, respectively.

`update_table.R` reconstructs the supplementary table's susieLMM column
from all 752 saved fits. It verifies convergence, drug-dose alignment,
agreement with the adopted mappings, and Figure 6 drug-pair counts for all
four methods before writing. Job **22608433** passed; only the susieLMM
column changed. See `Supplementary_Table_1_All_Drugs_README.md` for details.

Manuscript compile job **22608434** produced a 16-page main article and
17-page supplement. All figure and section references resolve. The main
article retains eight pre-existing unresolved bibliography keys; the
supplement retains two pre-existing overfull lines in the simulation details.

The scratch revision directory contains copies of the TeX and PDF files
from before this revision, plus the previous supplementary table artifacts.
