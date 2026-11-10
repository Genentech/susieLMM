# Figure 5 covariance candidate

Submitted run (2026-09-28):
`/cv/scratch/u/chub9/susielmm/jost_covariance_20260928T205222Z_v2`.
Jobs: initialize 22536871; preparation array 22536872; fitting array 22536873;
aggregation/figures 22536874. Read `submission.tsv` and `logs/` in that run.
The earlier directory without `_v2` records a failed baseline preflight; its
dependent jobs were cancelled before any model fitting. No old results were changed.

This isolated sensitivity analysis retains the existing normalized Jost data,
7559 genes, 4098 fingerprints, five NTC folds, and fitting settings. It replaces
only the susieLMM correlation kernel with `corpcor::cov.shrink` divided by its
mean diagonal. Nothing writes to existing figures, baseline assets, manuscript
files, or prior fit directories. All generated data and figures stay in a new
scratch run directory, outside Git.

Submit with `JOST_COVARIANCE_ROOT=/new/scratch/path bash submit.sh`.
The launcher refuses to reuse an existing analysis directory and freezes scripts
and susieR/susieLMM packages before submission. No array has a concurrency cap.

The dependency chain is initialization, six covariance preparations, 1618 fitting
chunks of up to ten cells, then aggregation and rendering. The fits cover 2110
NTCs (five folds, each trained on the other 1688 NTCs) and 14025 perturbed cells
(covariance trained on all 2110 NTCs). Ordinary SuSiE is not refitted: its original
paired NTC refits and Top-K curves are reused. The old correlation fits and Top-K curve
are retained in the comparison figure. Existing normalization remains fixed,
including its shared-data dependence.

Initialization matches source gene/cell identities and model versions, verifies
the original centering convention, and compares the cached fitter against the
package on a small unequal-variance example. Each NTC preparation checks its raw
responses against the original fold and verifies that `cov2cor(C)` reproduces the
old shrinkage correlation. Worker outputs retain full PIPs, credible sets, target
ranks, variance estimates, warnings, and inner/outer convergence flags. Results
are checkpointed per cell; existing cell files are read and validated, not replaced.

The final job checks complete cell coverage and creates:

- `figures/Figure5_covariance_candidate.pdf` and `.png`: SuSiE versus covariance
  susieLMM, with held-out NTC maximum-PIP density and perturbed-cell Top-K accuracy.
- `figures/Figure5_covariance_comparison.pdf` and `.png`: adds the old correlation
  susieLMM to both panels.
- `summary/`: maximum-PIP, rank, credible-set, covariance, and convergence summaries.

The NTC baselines come from the current paired fivefold fits in
`jost_crossfit/exploration_output/exploration_combined.rds`, aligned by cell name
and index. The older PDF-extracted NTC maxima do not match the current figure
and are deliberately excluded. The existing Top-K baseline CSV was extracted
by the earlier Figure 5 workflow; its precision is retained as saved.
Credible-set recovery is recorded for the new covariance fits; it is not
silently substituted for the Top-K endpoint.
No significance tests, threshold tuning, or manuscript replacement are performed.
The figure job may finish with nonconverged fits included; inspect
`summary/fit_diagnostics.csv` and cell-level diagnostics before adoption.

All 16,135 fits in the submitted run converged. The initial candidate used
default `geom_density` smoothing, unlike the original Figure 5. Rendering job
22540201 corrected this using the original reflected Gaussian density with
bandwidth 0.02 and 4,096 grid points for every method. The corrected files have
the suffix `_boundary_corrected`; the first candidate and original manuscript
figure remain untouched. The audit matched all 2,110 paired baseline maxima
to the original figure inputs and reproduced both original density curves to
within 8e-15. No fits, numerical summaries, or Top-K results changed.

`render.R` renders directly from saved summaries and is also called by
`aggregate.R` in future runs. Set `JOST_FIGURE_SUFFIX` to a new suffix when
replotting an existing run; existing figures are never overwritten.
