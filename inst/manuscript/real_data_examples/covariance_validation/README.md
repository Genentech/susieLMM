# Replogle null-covariance validation

This workflow compares two estimates of the null gene-gene correlation matrix
in the Replogle K562 genome-wide CRISPRi experiment:

- `Sigma_cell`: shrinkage correlation of Gamma-Poisson Pearson residuals from
  individual non-targeting control cells.
- `Sigma_DE`: shrinkage correlation of signed DE Z-scores from repeated random
  pseudo-treatment/control assignments of those same control cells.

## Data and preprocessing

The workflow reads `DS000019892` through Genentech's DatasetDB, using the
non-targeting controls from the Replogle K562 genome-wide experiment. Public
Replogle K562 genome-wide data are available as
[`ReplogleWeissman2022_K562_gwps.h5ad`](https://zenodo.org/records/7041849).
The retained preprocessing scripts require internal DatasetDB access and its
QC/run metadata; they do not directly load the public H5AD file. Raw cell-level
data are not distributed in this repository.

Cells must pass the
provided QC flag, must not be marked as doublets, and must have positive library
size. Runs with fewer than four retained controls are removed. Mitochondrial and
ribosomal genes are excluded, genes must be detected in at least 1% of retained
cells, and the 3,000 genes with largest binomial deviance are retained.

Library-size factors are frozen before feature filtering as `total_counts`
divided by its mean. The cells are split in half within every `Run_ID` to create
two cross-fit pools.

## Estimators

For each pool, the direct null model is fit with `glmGamPoi` using fixed effects
for the provided `batch` and the plate derived from `Run_ID`. For gene `g` and
cell `i`, the Pearson residual is

```text
(Y_gi - mu_gi) / sqrt(mu_gi + alpha_g * mu_gi^2).
```

Residuals are centered within `Run_ID` before applying `corpcor::cor.shrink`.

For `Sigma_DE`, pseudo-treatment labels are balanced independently within each
`Run_ID`. Every Monte Carlo repetition refits the full Gamma-Poisson model,
including dispersion estimation, with design `~ batch + plate +
pseudo_treatment`. Its signed statistic is the fitted pseudo-treatment
coefficient divided by its model-based standard error. The default full run has
1,000 repetitions, 500 in each cross-fit pool. Fold-specific covariance
estimates are averaged to form each final matrix.

## Reproduction

From the repository root:

```bash
inst/manuscript/real_data_examples/covariance_validation/submit.sh
```

The ignored run directory contains the final matrices, fold-specific matrices,
gene and cell metadata, fit diagnostics, numerical comparisons, eigenvalues,
the common-gene heatmap/scatter/eigenvalue figure, and reliability-aware matrix
validation summaries. To rerun only the final integrity and reliability checks
after aggregation, run `Rscript
inst/manuscript/real_data_examples/covariance_validation/validate.R` inside a
scheduler allocation.

For a visual comparison on the empirical-correlation scale before identity
shrinkage, run `Rscript
inst/manuscript/real_data_examples/covariance_validation/plot_unshrunk.R` inside
a scheduler allocation. This exactly reverses each fold's saved `corpcor`
shrinkage intensity; it does not estimate an additional scaling factor.

`convergence.R` recomputes the DE covariance at nested Monte Carlo sample sizes
and records its agreement with the direct cell-level estimate. The production
manuscript validation uses 5,000 total pseudo-DE contrasts, split evenly across
the two cross-fit cell pools.
