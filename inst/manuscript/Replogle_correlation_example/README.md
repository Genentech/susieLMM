# Replogle correlation example: main and supplemental figures

Self-contained copy of the accepted figure renderers and frozen aggregate
inputs from `susie-lmm-analysis` commit `9a2ea72`. R scripts and inputs are
copied unchanged; the launchers resolve this manuscript folder. There is no
runtime dependency on the analysis checkout, raw-data service, cached RDS
objects or the susieLMM package. Source and copied-file hashes are recorded in
`SOURCE_PROVENANCE.json`.

The original analysis used Replogle K562 control cells accessed through
Genentech's DatasetDB (`DS000019892`). Public K562 genome-wide data are available
as [`ReplogleWeissman2022_K562_gwps.h5ad`](https://zenodo.org/records/7041849).
This bundle contains derived aggregate inputs, not raw cell-level expression.
The portable rendering commands below use only those saved inputs and do not
require DatasetDB access; rerunning the original preprocessing is a separate
workflow.

## Reproduce both figures on the cluster

From the root of this checkout (including `susie-lmm-fork`):

```bash
bash inst/manuscript/Replogle_correlation_example/reproduce.sh
```

The script submits two independent aibt jobs, each requesting one CPU, 4 GB
and up to 10 minutes, and prints their job IDs and output paths. Each job
snapshots its code/inputs and writes PNG/PDF, numerical audit tables, hashes
and session information under this folder's `outputs/figure48/JOB_ID/` or
`outputs/supplement48/JOB_ID/`. Logs are under `logs/`. These generated
folders are ignored by Git. Existing figure parts are not overwritten.

The launchers use the existing CEDAR R environment on this cluster. For a
portable rerender elsewhere, with R/Cairo, ggplot2, scales and patchwork:

```bash
Rscript --vanilla /path/to/Replogle_correlation_example/figure48/render.R /path/to/new-main-output
Rscript --vanilla /path/to/Replogle_correlation_example/supplement48/render.R /path/to/new-supplement-output
```

Each output directory must be new or empty. Reference environments are in
`figure48/reference_sessionInfo.txt` and `supplement48/reference_sessionInfo.txt`.
Both renderers verify input checksums. The supplement recomputes the original
2,000 run-bootstrap replicates and checks the saved intervals. Fonts and
rendering libraries can affect pixel identity; PDF creation metadata may vary.

## Main figure

`figure48/render.R` generates `combined_module_cellcycle_heatmap.{png,pdf}`:
48 genes in six eight-gene cores (ribosomal/translation, glycolysis-rich,
globin-associated/mixed, chaperone-rich/mixed, S phase and G2/M). Gene/module
order is frozen; correlations are measured in 31,664 held-out NTC cells.
Colors saturate beyond +/-0.6, and self-correlations are grey. Text is 20%
larger than the original figure, with module names enlarged another 20%.

## Supplemental figure

`supplement48/render.R` generates `supplementary_networks_replication.{png,pdf}`,
a single row with two columns. A shows all six core networks (48 nodes and
158 within-core edges), selected with |discovery r| >=0.10 and colored by
held-out r. B shows all 15 eligible discovered communities across 134 held-out
runs, with equal-run means, bootstrap intervals and counts of positive runs.
Panel B text is enlarged 50%. There is no sensitivity panel. Standalone A/B
figures and node/edge/bootstrap CSVs are also emitted. See
`SUPPLEMENT_CAPTION.md` for the detailed caption.

The original split was by complete Run_ID groups within three plates:
135 runs/31,886 cells for discovery, 134 runs/31,664 cells for validation;
both batches of each run stayed together. Normalization was fitted separately
in each split. Panel B averages every within-core gene pair per held-out run,
then averages runs equally. Its intervals describe the mean, not the range
of individual runs. Runs share a dataset and normalization, so they are not
independent biological cohorts. Annotations and prioritization are exploratory.
See `holdout_audit.json` and the frozen input provenance for details.

## Copied figure parts

The reviewed PDF and PNG copies are stored separately in `../figure_parts/`:

- `Replogle_correlations_main.{png,pdf}`
- `Replogle_correlations_supplement.{png,pdf}`

They retain the analysis originals' exact bytes. This copy does not modify
manuscript prose or replace any currently adopted manuscript figure. To
refresh them later, review newly generated outputs first, then copy the main
and supplemental filenames above to these named destinations.

## Verification

Jobs **23791383** (main) and **23791384** (supplement) completed from this
new manuscript location. Both PNGs and all checked numerical outputs matched
the accepted analysis figures byte for byte. The copied PDFs also retain
the source bytes. See `VERIFICATION.json`.
