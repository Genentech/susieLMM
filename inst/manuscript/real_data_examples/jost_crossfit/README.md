# Figure 5: fivefold Jost fits

The 2110 NTC cells are assigned to five balanced folds with seed 20260910.
Each susieLMM correlation estimate uses 1688 training NTCs and evaluates the
other 422. All 7559 shared genes and 4098 reference fingerprints are retained;
SCTransform normalization and the reference dictionary are fixed.

Run `sh submit.sh` from this directory. The dependency chain downloads and
normalizes the public GSE132080 inputs (`bootstrap_data.R`), prepares one
covariance eigendecomposition and rotated design per fold (`prepare.R`),
and fits the paired NTC PIP vectors (`explore_worker.R`). Despite its
historical filename, that worker produces the fits used in the current
maximum-PIP analysis. `explore_aggregate.R` validates and combines those
vectors into the scratch-only `exploration_combined.rds` object.

After completion, run `sbatch ../jost_pip_distribution_tests/job.sh` for
the supplementary tests and maximum-PIP densities, then
`sbatch ../jost_pip_distribution_tests/figure5_job.sh` for Figure 5.
All jobs use Slurm account/QoS `fdfm_caris_ben`.

The positive-cell Top-K panel retains the original fits, in which positive
cells never contribute to the NTC covariance. The original fitting code is
`../run1y_jost.R`; its launcher is `../submit_RNAFingers2jost.sh`.
`../aggregate_jost_topk.R <original-jost-data-rds> <fit-directory> <output-csv>`
reproduces the ranking calculation. The accepted aggregate table is in
`../jost_pip_distribution_tests/summary/top_k_accuracy.csv`. Original
processed inputs and fitted objects are external; no historical figure is
needed to regenerate the current figure from the retained aggregate tables.
