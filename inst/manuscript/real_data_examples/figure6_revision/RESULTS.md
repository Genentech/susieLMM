# Figure 6 audit and revision

## Manuscript adoption (2026-09-12)

The user adopted the correlation-only `Figure6_revision_recommended` as
`Figure6.pdf`. Main text, abstract, discussion, and supplement now use the
mean-centered comparison below. Covariance remains a supplementary sensitivity.
The original figure is preserved as `Figure6_original_raw`.

Both original descriptive stories persist after mean correction. Disagreement
is 47/188, 56/188, 66/188, and 90/188 across increasing doses (25.0%, 29.8%,
35.1%, 47.9%); different non-empty outputs account for 22, 31, 38, and 69.
SuSiE/susieLMM counts for TRA2B, POLRMT, and TSEN2 are 65/12, 41/15, and 38/6.
BAP1 is retained in 56/56 conditions, SUDS3 in 33/30. The same original eight
genes are shown with all four primary methods in `FigureS_chemical_descriptive`.
These examples and dose differences remain descriptive, not truth labels.

The existing five-drug PIP illustration was also updated from saved fits.
The old claim of lost Nilotinib--BCR support at 10,000 nM no longer applies:
both mean-centered methods have near-unit PIP. Dasatinib--BCR at that dose
has SuSiE/LMM PIP 0.987/0.705. `chemical_5drugs_mean_centered` replaces the
old illustration in the supplement. Plot/adoption job 21395252 reuses saved
fits and writes aggregate diagnostics under scratch `summary/descriptive_*`.

## Completed exploratory audit

The source review and paired fits resolve the scaling concern: retain
`standardize=FALSE`. Supplying a full control covariance rather than a
correlation matrix gives susieLMM 55.7% target-pair precision and 14.8% AP,
compared with 46.1% and 14.8% for RNA Fingerprinting. It maps fewer compounds
(59 versus 65). Covariance input therefore changes its selectivity; the
LMM is not intrinsically an intermediate operating point. The uncertainty
intervals do not establish superiority over the pipeline, and PC-SuSiE has
the highest pooled AP point estimate (16.0%).

## Scaling

The outer option scales the dictionary once. The inner `FALSE` settings
preserve the coefficient/prior coordinates after whitening, whose weights
change during variance estimation. Switching the inner option without
transforming those quantities changes the model. Commit `7ccf3b1` added the
outer option deliberately with default FALSE; it does not document a more
specific historical rationale. The learned dictionary units are meaningful,
and its column scales are already similar.

In 12 paired conditions spanning all four doses, switching the outer option
left every susieLMM credible set unchanged. The largest PIP change was
0.008114 and mean absolute changes were 0.0000135--0.0000178. All pilot final
fits converged and both raw methods reproduced the accepted credible sets.
The earlier audit's scaling concern is therefore not a substantive explanation
of the Figure 6 comparison. See `SCALING_AND_COVARIANCE.md` for the source review.

## Complete first-stage real-data comparison

All analyses retain the same 188 compounds, 752 drug-dose conditions, and
7,720 dictionary genes. Target annotations define 979 positive pairs among
17,578 unique compound pairs. Scores are Jaccard overlap of the union of
credible-set genes across doses; AP includes zero-score ties. These are
annotation-retrieval metrics, not validated drug-gene accuracy or biological FDR.

| Method | Mapped compounds | Precision | Recall | Pooled AP |
|---|---:|---:|---:|---:|
| Original SuSiE | 145 | 9.26% | 29.83% | 7.33% |
| Original susieLMM | 111 | 25.03% | 19.82% | 13.04% |
| Mean-centered SuSiE | 137 | 11.71% | 29.21% | 8.19% |
| Mean-centered susieLMM | 102 | 27.14% | 20.43% | 13.98% |
| Mean-centered susieLMM, unshrunk correlation | 102 | 29.52% | 20.02% | 13.64% |
| PC-SuSiE | 82 | 44.50% | 16.96% | 15.98% |
| Released RNA Fingerprinting | 65 | 46.11% | 16.96% | 14.76% |

Both outer scaling choices for ordinary SuSiE give the same operating-point
precision and recall across the complete screen, with negligible AP difference.
Mean subtraction improves the LMM's pooled AP modestly. Removing the fixed
correlation shrinkage floor increases precision but lowers recall and AP; it
does not produce a clear overall improvement.

The PC comparator is essential. It subtracts the DMSO mean and 30 control
PCs from the response, following the released preprocessing operation, and
then runs public SuSiE with the full dictionary and L=20. This is not a
complete RNA Fingerprinting reconstruction: the released pipeline also screens
to 100 fingerprints, uses L=10 and bundled SuSiE, propagates reference
uncertainty, filters evidence/purity, and proposes joint fingerprints.
The PC comparator's strong performance shows that preprocessing accounts for
much of the pipeline contrast; it is not accurately described as just extra
filtering after the same regression.

With 1,000 paired compound bootstrap resamples, the mean-centered LMM's pooled
AP difference is +5.79 percentage points versus ordinary SuSiE (95% interval
1.36 to 12.39), -0.78 versus RNA Fingerprinting (-4.30 to 3.06), and -2.00
versus PC-SuSiE (-5.76 to 1.80). The latter intervals do not establish
equivalence; they show that the data do not resolve these AP differences.

## Dose and weighting sensitivity

At 10,000 nM the LMM has the highest AP point estimate. Its difference versus
RNA Fingerprinting is +2.46 percentage points, but a 5,000-resample paired
bootstrap interval spans -0.76 to 6.21. No superiority claim over the pipeline
is supported at that dose. All four doses and all three main comparators were
tested, with a maximum-absolute-error simultaneous bootstrap interval also
reported across the 12 contrasts. Only the LMM-versus-SuSiE comparison at
1,000 nM has a simultaneous interval entirely above zero (0.22 to 11.58 points).
This dose follow-up was exploratory, motivated by the observed dose curves.

Weighting changes the ranking. Equal weight per evaluable compound (165 have
at least one target-annotated peer, including unmapped compounds) gives target
macro AP of 17.93% for mean-centered SuSiE, 16.17% for the LMM, 14.75% for
PC-SuSiE, and 14.63% for RNA Fingerprinting. Thus the improvement over SuSiE
is specifically in pooled pair retrieval, not every reasonable utility measure.
Broader pathway annotations also fail to establish general LMM superiority.
The nonspecific `Others` pathway is excluded from that secondary endpoint.

## Empirical-control validation

The complete first-stage experiment has 50 paired seeds and six signal/noise
levels, including zero: 300 queries and 1,200 public-regression fits, plus
the released downstream classifier. Query backgrounds are bootstrap means
of 200 held-out DMSO cells. Each non-null query combines three uniformly
selected causal fingerprints drawn from the released uncertainty distributions.
Training controls estimate the mean, PCs, and correlation matrix. The existing
SCT normalization is shared, so this is conditional semi-synthetic validation,
not fully cross-fitted normalization or independent biological replication.

Every method returns zero credible sets on all 50 null queries. At SNR 0.01,
recovery is 4.0% for ordinary SuSiE and both LMM variants, 4.67% for PC-SuSiE,
and 0.67% for RNA Fingerprinting. At SNR 0.05, recovery is 100% for the three
regression approaches and 90.67% for RNA Fingerprinting. At higher signal
levels all methods reach 100% recovery, with few false sets. Five-fold
null-evidence calibration is a no-op here: all training-null maximum scores
are minus infinity. These data do not demonstrate a distinctive correlation-
based LMM advantage, and the experiment is too easy to be the centerpiece
of a superiority claim. Preserve it as a supplementary check.

The classifier's joint-fingerprint Monte Carlo draws now have deterministic
per-query seeds. Its function body is unchanged and worker-count independence
was tested. The initial parallel-RNG output is retained for sensitivity review.
No assignment changed in any of the 300 queries after fixing the worker seeds.

All first-stage final fits and all LMM outer variance updates converged:
5,264 real-data fits, 12 additional outer-scaling pilot fits, and 1,200
semi-synthetic regression fits. The LMM implementation internally suppresses
some SuSiE warnings; convergence statements are based on final flags and
saved outer histories, not absence of warning text.
These checks establish that the recorded stopping criteria were met, not a
global joint optimum. The package stops its alternating loop on variance
changes and then performs a final conditional SuSiE refit without another
variance update; long final refits deserve particular caution in interpreting
the word "converged."

## Additional covariance-input check

A control-only variance diagnostic found 10th/50th/90th percentiles of
0.260/0.894/1.164 and a variance CV of 0.448. Correlation kernels impose a
constant diagonal despite this heterogeneity. A final exploratory arm uses
`corpcor::cov.shrink` to preserve gene-specific variances, normalized to unit
mean diagonal. It keeps all other model settings fixed. It is evaluated on
all 752 real conditions and the 150 null/weak-signal queries at SNR 0, 0.01,
and 0.05. All 752 real-data fits and 150 null/weak-signal fits passed the
final and outer stopping criteria.

| Covariance-based susieLMM endpoint | Result |
|---|---:|
| Mapped compounds / conditions | 59 / 120 |
| Predicted / annotation-positive predicted pairs | 273 / 152 |
| Target-pair precision | 55.68% |
| Target-pair recall | 15.53% |
| Pooled target-pair AP | 14.759% |
| Equal-compound target macro AP | 13.72% |
| Null queries with credible sets | 0 / 50 |
| Recovery at SNR 0.01 | 0.67% |
| Recovery at SNR 0.05 | 99.33% |

The RNA Fingerprinting pooled AP is 14.763%. Their numerical AP difference
is effectively zero, but this is not a formal equivalence result: the
pointwise paired bootstrap interval for covariance-LMM minus RNA Fingerprinting
is -3.44 to +3.86 percentage points. The precision difference of +9.57 points
also has an interval crossing zero (-5.46 to 24.24). Simultaneous AP intervals
across the four covariance-LMM comparisons are included in the extended figure
and table; none excludes zero.

Full covariance is a useful, more selective operating point, not a general
performance improvement. It improves pooled AP over the correlation input
but loses compound coverage, recall, equal-compound AP, and weak-signal
recovery at SNR 0.01. Its 99.33% recovery at SNR 0.05 exceeds the pipeline's
90.67%, but ordinary SuSiE and PC-SuSiE also recover 100%; this is not a
distinctive LMM advantage. The covariance matrix retains gene-wise variance
estimates with shrinkage intensity 0.0531 and the original correlation
shrinkage intensity 0.8772.

A live diagnostics edit caused 23 real-data workers to exit with a parsing
error after serializing their completed fits. All 902 expected covariance
result files were independently checked for task/response alignment, vector
dimensions, finite PIPs and coefficients, credible-set membership, variance
estimates, and stopping flags before aggregation. All passed. The error was
in execution bookkeeping after saving, not a missing or failed model fit.

Complete extension outputs are in `covariance_comparison/summary`.
`Figure6_revision_covariance_comparison.pdf` is the final comparison candidate
showing both covariance choices, the PC baseline, the released pipeline,
ranking curves, dose trends, and uncertainty. This is the most complete new
Figure 6 for reviewing the analysis. `Figure6_covariance_sensitivity.pdf`
also shows the control variance distribution and weak-signal validation.

## Recommended interpretation

A defensible positive statement is: "In this screen, susieLMM achieved higher
pooled target-pair AP than ordinary SuSiE and similar observed AP to RNA
Fingerprinting, with covariance-dependent precision and compound coverage."
State the covariance estimator and retrieval objective explicitly. Do not
claim universal superiority, equivalence established by a nonsignificant
difference, or validated biological FDR from these annotations.

Include the PC-only comparator. Retain the correlation/covariance sensitivity
and equal-compound metric, and put the ceiling-prone semi-synthetic experiment
in the supplement. Independent replicate or orthogonal mechanism validation
would be more informative for a stronger biological superiority claim than
selecting another favorable summary of this same screen.

## Files and reproduction

`Figure6_revision_recommended.pdf` is the quantitative real-data revision:
annotation agreement/coverage, Jaccard PR curves, dose-specific AP, and paired
bootstrap AP contrasts. It preserves the original `Figure6.pdf` and manuscript.
`Figure6_revision_candidate.pdf` retains the initially planned combination
with semi-synthetic validation; the ceiling behavior makes it less informative.
`Figure6_revision_real_data.pdf`, `Figure6_revision_validation.pdf`, and
`Figure6_revision_dose.pdf` retain the other views.

Data and all per-query results are under
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911`.
The `summary` directory contains full mappings, diagnostics, all endpoint
tables, per-compound AP, paired bootstrap intervals, dose intervals, validation
replicates, and calibration thresholds. No data or fitted objects were committed.

Run `bash inst/manuscript/real_data_examples/figure6_revision/submit.sh` in this
project environment to reproduce the first-stage workflow using its existing
public inputs and installed libraries. All computation runs under Slurm with
account/QoS `fdfm_caris_ben`. The covariance extension has separate preparation,
worker, and aggregation scripts in the same directory.
