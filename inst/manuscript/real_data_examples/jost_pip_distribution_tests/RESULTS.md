# Jost PIP distribution comparisons

The user subsequently removed the all-PIP panel from Figure 5 and asked that
it not be moved to the supplement. The active figure now shows maximum-PIP
density (A) and Top-K recovery (B), rendered in job 21397154. Section 3.4 and
the caption describe these endpoints; the supplemental methods retain the
maximum-PIP test and its original multiplicity adjustment. The complete
exploratory results below are preserved as an analysis record, not current
manuscript content.

Rebuild 21397178 completed with 18 main pages and 18 supplementary pages,
resolved references, and no new overflow warnings.

The violin represents one maximum PIP per non-targeting control cell, not all
PIPs or all cell types. The following comparisons use the complete, verified
paired fivefold fits: 2,110 NTCs and 4,098 fingerprints, or 8,646,780 PIPs per
method. No model was refitted and no PIP was subsampled for the density plots.

## Maximum PIP

| Quantity | SuSiE | susieLMM |
|---|---:|---:|
| Mean maximum PIP | 0.312030 | 0.262365 |
| Median maximum PIP | 0.174200 | 0.138856 |

The median paired difference (susieLMM minus SuSiE) is -0.017164; 69.05% of
cells have lower maxima, 27.35% higher maxima, and 3.60% ties after numerical
rounding. The two-sided paired Wilcoxon p-value is 1.2272e-92, or 2.4544e-92
after Holm adjustment across the three pooled tests. The paired sign test
also rejects equal probabilities of increases and decreases (p=2.2073e-87).
The reduction is modest in magnitude and statistically detectable under
these conditional cell-level tests. Calling it statistically nonsignificant
would be inconsistent with this analysis.

## All PIPs

The full distribution differs, but the change is not a uniform movement
toward smaller PIPs. The paired-cell CDF permutation test gives Monte Carlo
p=0.0001, the resolution limit for 9,999 swaps. The largest absolute CDF
difference on the fixed grid is 0.05554 at PIP 0.003073. At that threshold
susieLMM has fewer PIPs at or below the threshold; elsewhere it has more.
The CDF differences range from -0.05554 to +0.03010, so the curves cross.

| Quantity | SuSiE | susieLMM |
|---|---:|---:|
| Mean PIP across all entries | 0.00455453 | 0.00440345 |
| Median PIP across all entries | 0.00344725 | 0.00359440 |
| Exactly zero PIPs | 3.934% | 5.261% |
| PIPs at least 0.05 | 0.3333% | 0.2422% |
| Mean total PIP per cell | 18.66446 | 18.04533 |

The Wilcoxon test of total PIP per cell gives p=9.0427e-97 (Holm p=2.7128e-96),
but its paired rank tendency is **upward**, not downward. Total PIP increases
in 73.79% of cells and decreases in 22.46%; the median paired change is
+0.013648. The mean is lower because a smaller subset has larger decreases.
The paired sign test confirms the majority direction (p=4.3015e-134).
Therefore, the lower mean total PIP and tiny Wilcoxon p-value must not be
combined into a claim that the test establishes uniformly reduced support.

The results are consistent with less high-confidence null support alongside
redistribution among small PIPs. They do not establish a distinct gain in
positive-target recovery or posterior calibration.

## Robustness and interpretation

All three comparisons remain significant within every held-out fold after
Holm adjustment across 15 fold-specific tests (all adjusted p-values below
0.001). These tests do not treat the five folds as independent replicates.
They are conditional on the saved inputs and fitted covariance matrices;
overlapping training folds and shared normalization are not refitted during
testing. They are not unconditional error guarantees for the entire pipeline.

Wilcoxon tests use one value per matched cell; the all-PIP omnibus test swaps
each cell's entire vector. No test treats the 8.65 million entries as
independent observations. The exact assumptions, fixed grid, rounding, and
plotting conventions are in [README.md](README.md), with links to the
[R Wilcoxon documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/wilcox.test.html)
and [permutation-method reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC4010955/).

Initial analysis job 21375894 completed. Rendering revision 21376421 improves
the all-PIP axis and CDF display without changing the tested endpoints, grid,
random seed, or data. On 2026-09-12 the user adopted the maximum-PIP and all-PIP
density panels with the existing Top-K curve as a three-panel Figure 5.
Rendering job 21382653 completed. Section 3.4 and the supplement now report
the paired signed-rank and whole-cell permutation tests, including their
conditional interpretation and the mixed direction of all-PIP changes.
Manuscript rebuild job 21382950 completed with all references resolved;
the main article has 17 pages and the supplement has 16. Layout review is
recorded in job 21382976.
