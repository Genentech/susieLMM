# Jost three-method comparison

Status (2026-09-11): this candidate figure and the secondary singleton analysis
have **not been adopted for the manuscript**. At the user's request, the paper
was restored to the earlier fivefold PIP/Top-K analysis. Keep these results for
review; do not automatically promote them into the paper. `plot.R` writes only
`Figure5_three_method_crossvalidated.{pdf,png}` and leaves the active
`Figure5.{pdf,png}` unchanged.

This comparison uses the full 7,559-gene, 4,098-fingerprint Jost analysis and
all 2,110 NTCs and 14,025 cells with a target represented in the dictionary.
The normalized inputs are shared. SCTransform is held fixed; the holdout
applies to background estimation and confidence calibration, not normalization.

The existing five balanced NTC folds (seed 20260910) are retained. In rotation
`r`, fold `r` is the test set, fold `r %% 5 + 1` calibrates confidence cutoffs,
and the remaining three folds estimate background. Positive cells are assigned
once across the five test rotations, balanced within guide where possible,
using seed 20260912. Thus each NTC is evaluated once and each positive cell is
evaluated once. A calibration NTC never enters that rotation's background fit.

Ordinary SuSiE and susieLMM use L=20 and the complete shared dictionary.
susieLMM uses a shrinkage correlation estimated only from training NTCs.
The released RNA Fingerprinting classifier uses its default top=100, L=10,
training-control mean subtraction, 30 control PCs, single-cell outlier terms, uncertainty propagation, and
credible-set filters. Calibration and test NTCs are passed as actual queries;
only training NTCs are marked as controls and excluded from prediction.

The released RNA Fingerprinting code is pinned to
4004c8d04c41cdccff22b982411121cc574d5ed1. Its classifier is reused directly,
with a checkpointing map and diagnostic instrumentation. No pipeline filter
is removed or relaxed. Per-cell RNG seeds make interrupted work resumable.

Default outputs and a prespecified grid of calibration NTC assignment budgets
(1%, 2%, 5%, 10%) are reported. Each method's returned credible sets are ranked
by its own component log Bayes factor. Thresholds may only remove returned
sets; a method already below a budget retains its default output. Consequently
the achieved test NTC assignment rates, rather than the requested calibration
budgets, are plotted. This is an empirical comparison, not a formal FDR bound.
Known-target recovery counts cells with the target anywhere in a retained set;
set sizes and per-target recovery accompany it to expose ambiguity.

The plotted curve evaluates a fixed 0--15% calibration-budget grid at 0.5
percentage-point increments and marks the four budgets above. RNA
Fingerprinting log Bayes factors are rounded to two decimal places to match
its public wrapper outputs. Ordinary SuSiE uses its default predictor
standardization; susieLMM uses its default `standardize=FALSE`, matching the
previous application. Native credible-set filtering is retained for each
method. This is a comparison of workflows, not a claim that all priors and
postprocessing choices are identical.

The initial caps are 100 iterations for ordinary SuSiE and 100 outer/final
iterations for susieLMM. Only nonconvergence triggers a retry at 1,000 ordinary
iterations or 500 outer/1,000 final mixed-model iterations. Initial warnings
and retry flags are retained. RNA Fingerprinting keeps its released 5,000
iteration cap. Aggregation requires complete results and checks convergence.

The primary protocol was fixed before examining the new comparison's outcomes.
`prepare.R` creates shared inputs and all rotations; `prepare_fold.R` can reuse
its exact preparation loop for independently scheduled rotations after shared
inputs exist, followed by `finalize_prepare.R`. `validate.R` compares cached
mixed-model fits and the instrumented classifier with their public functions.
After preparation and validation, `launch.sh` submits both fitting workflows
and dependent aggregation. `job.sh` supplies the cluster environment.
After aggregation, `plot.R` regenerates the candidate figure using only the aggregate
tables in `summary/`, without loading cell-level data or refitting models.

All cell-level inputs, manifests, and outputs live outside Git under
`/cv/scratch/u/chub9/susielmm/jost_comparison`. Only non-identifying aggregate
tables, figures, and scripts are written to the repository. All computation
runs under Slurm with account/QoS fdfm_caris_ben.

## Completed results

Production jobs 21343711 (paired regressions) and 21343710 (RNA Fingerprinting)
and aggregation 21343712 completed. All 54,735 query--method evaluations were
present and converged, with no fitting warnings or iteration-cap retries.

| Native output | SuSiE | susieLMM | RNA Fingerprinting |
|---|---:|---:|---:|
| Held-out NTC assignment | 239/2110 | 204/2110 | 39/2110 |
| Known target recovered in any set | 1439/14025 | 1405/14025 | 1409/14025 |
| Median positive-cell set size | 1 | 1 | 3 |
| Mean positive-cell set size | 1.22 | 1.22 | 12.68 |

The calibrated SuSiE/susieLMM curves nearly coincide. RNA Fingerprinting has
the better any-set recovery versus NTC assignment tradeoff. This comparison
does not establish an overall susieLMM advantage.

## Secondary resolution diagnostic

The different set-size distributions motivated an exploratory singleton-set
analysis after the primary results were inspected. `resolution.R` keeps only
singleton sets and recalibrates confidence thresholds specifically for
singleton assignments, using the same disjoint calibration folds and budget
grid. It does not refit or change any method. The primary comparison remains in
`Figure5_three_method_crossvalidated`; the additional curve is
`FigureS_Jost_singleton_recovery`. Neither is currently included in the paper.

At the 0.5% calibration budget, SuSiE/susieLMM/RNA Fingerprinting assigned
13/13/14 test NTCs and recovered the target in a singleton set for 759/795/309
positive cells (5.41/5.67/2.20%). This identifies a resolution-specific
comparison with the full pipeline, but ordinary SuSiE and susieLMM remain
similar. Multiple singleton sets can coexist in a cell; this is not the
accuracy of an exclusive single-gene classification. The endpoint was not
prespecified and must be described as exploratory if subsequently reported.

Job 21350549 repeated aggregation to cache validated scratch-only records;
21350825 generated the secondary diagnostic. `compile_job.sh` builds the
manuscript and supplement in scratch and copies the resulting PDFs back.
