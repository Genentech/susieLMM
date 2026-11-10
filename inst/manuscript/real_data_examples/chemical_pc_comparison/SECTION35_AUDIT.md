# Section 3.5 analysis audit — 2026-09-11

The present chemical-screen results support improved annotation agreement over
ordinary SuSiE, with reduced retrieval, but do not establish superiority over
the released RNA Fingerprinting pipeline. The most useful next experiment is
to compare known-signal recovery at matched held-out negative-control error
rates, after harmonizing the regression inputs and priors. This tests the
methodological contribution more directly than drug-class concordance.

This audit read the project memory, current main manuscript, relevant
supplement, preprocessing/worker/aggregation code, and the exact RNA
Fingerprinting source used by the comparison. It independently recomputed
metrics from saved public sci-Plex mappings. No manuscript, accepted figure,
or fitted model was changed.

## What the existing results say

There are 188 compounds, 752 drug-dose conditions, and 17,578 distinct compound
pairs. Of these pairs, 979 share at least one case-normalized, comma-separated
target-annotation token, a 5.57% base rate. A predicted pair shares at least one
gene in the union of its compounds' reported credible sets across doses.

| Method | Compounds mapped | Annotated-positive/predicted pairs | Precision | Recall | Jaccard average precision |
|---|---:|---:|---:|---:|---:|
| SuSiE | 145 | 292/3,152 | 9.26% | 29.83% | 7.33% |
| RNA Fingerprinting | 65 | 166/360 | 46.11% | 16.96% | 14.76% |
| susieLMM | 111 | 194/775 | 25.03% | 19.82% | 13.04% |

These are **annotation-retrieval metrics**, not direct-target accuracy,
credible-set coverage, or biological FDR. Two compounds can share an annotated
target while being assigned to the wrong gene. Conversely, compounds with
different annotations can genuinely converge on the same downstream program.
The annotations also mix molecular targets and broad families/classes.

The abstract and Section 3.5 still quote 14.1%, 29.6%, and 37.0%, whereas the
current Figure 6 workflow and Discussion use the corrected pair-retrieval
interpretation. The caption still describes the previous bar plot. These
parts need synchronization before submission.

The older statistic changes two things simultaneously: it compares entire
target strings, and it counts a drug pair once **per shared gene**. For
example, `HDAC` and `EGFR,HDAC,HER2` count as different under exact-string
comparison. The gene-weighted statistic also gives a pair more weight when
it shares many genes. Neither choice should silently stand in for distinct
drug-pair precision. Recomputing all four combinations shows:

| Annotation / counting unit | SuSiE | RNA Fingerprinting | susieLMM |
|---|---:|---:|---:|
| Exact strings, repeated per shared gene: old concordance | 14.09% | 29.55% | 37.01% |
| Exact strings, distinct pairs | 5.96% | 32.22% | 16.65% |
| Overlapping tokens, repeated per shared gene | 20.35% | 55.60% | 50.00% |
| Overlapping tokens, distinct pairs: current precision | 9.26% | 46.11% | 25.03% |

Thus the apparent superiority in the old statistic is not robust to either
change. Fewer selections do not mathematically guarantee higher concordance;
the identity and distribution of the selections matter.

## Additional computations completed

All endpoints below were evaluated descriptively; none was used to tune fits
or select a new primary analysis.

* **Comparable recall:** Thresholding the existing gene-set Jaccard scores to
  recover exactly 166 annotated-positive pairs gives susieLMM 166/440 = 37.73%
  precision and RNA Fingerprinting 166/338 = 49.11%, both at 16.96% recall.
  Thresholds are 0.125 and 1/19, respectively. These retain all ties. Even this
  comparison does not reveal a susieLMM precision advantage. It only explores
  scores derived from already-filtered mappings, not the full posterior
  confidence frontier; thresholds were not independently validated.
* **Additional discoveries:** susieLMM predicts 494 pairs absent from RNA
  Fingerprinting; 35 have target overlap (7.09%). The pipeline predicts 79
  pairs absent from susieLMM; seven have overlap. The two methods share 159
  annotated-positive predicted pairs. All 65 compounds mapped by the pipeline
  are also mapped by susieLMM. Of the 494 additional pairs, 316 involve at
  least one of the 46 newly mapped compounds, and 29 of those have target
  overlap. More mapped compounds alone is not verified additional power.
* **Gene-selection sensitivity:** With the existing 3,000-gene DMSO-selected
  fits, SuSiE/RNA Fingerprinting/susieLMM precision is 10.31/51.75/31.97%,
  recall is 28.29/16.65/17.57%, and AP is 7.63/15.17/11.27%. The main tradeoff
  persists. The existing sensitivity report still uses the old concordance
  definition; these are the corrected calculations.
* **Large-class influence:** After excluding the 38 compounds annotated to
  the Epigenetics pathway, RNA Fingerprinting/susieLMM precision is
  24.42/14.78%, recall is 6.99/11.31%, and AP is 7.73/7.57%. The AP difference
  nearly disappears, but susieLMM still does not dominate. All pathway
  exclusions, rather than just this exclusion, are saved.
* **Equal weight per query:** Among the 165 drugs with an annotated peer,
  macro query AP is 16.94/14.63/16.09% for SuSiE/RNA Fingerprinting/susieLMM.
  Macro precision, counting abstentions as zero, is 11.02/12.31/13.40%.
  This highlights dependence on the task definition and class size; it does
  not support switching to whichever endpoint favors susieLMM.
* **Dose:** At 1,000 nM, RNA Fingerprinting has both greater precision
  (95.76% versus 73.47%) and recall (11.54% versus 11.03%) than susieLMM.
  At 10,000 nM, AP is slightly higher for susieLMM (17.00% versus 16.44%),
  while precision remains lower. Report all doses. Greater disagreement
  between methods at high doses is not evidence that either becomes better.
* **PC-only comparator:** The existing, restricted-gene-SCT PC-SuSiE arm has
  precision 37.84%, recall 17.16%, and AP 15.03%. This is a useful strong
  comparator, but it needs full-object-SCT matching for the primary ablation.
* **Uncertainty:** A paired 1,000-resample compound bootstrap gives a
  susieLMM-minus-pipeline AP difference of -1.72 percentage points, with a
  descriptive 95% percentile interval of [-5.32, +1.77]. The precision
  difference is -21.08 points [-34.10, -8.19]; recall is +2.86 points
  [+0.32, +6.10]. Compound multiplicities weight pairs jointly, excluding
  self-pairs; this is not independent-pair binomial inference or replication
  across experiments. For susieLMM minus ordinary SuSiE, AP is +5.71 points
  [+1.68, +12.12].

## What I would change in the design

### 1. Separate the model ablation from the practitioner comparison

RNA Fingerprinting is more than SuSiE with extra filters. The exact
[released source](https://github.com/satijalab/rna-fingerprinting/blob/4004c8d04c41cdccff22b982411121cc574d5ed1/R/classify.R)
subtracts the control mean and 30 control-PC projections, screens 100
fingerprints, fits its bundled SuSiE implementation with L=10, uses 50 draws
of fingerprint uncertainty, applies evidence/purity filters, and can propose
joint fingerprints. The project instead compares it with unscreened,
uncertainty-free raw-response fits at L=20.

There is a further within-regression mismatch: `full_sct_raw_worker.R` leaves
`standardize` unspecified. Installed susieR 0.16.6 defaults to TRUE and
susieLMM 0.0.18 to FALSE. The saved dictionary columns are not unit-scaled:
SD ranges from 0.00764 to 0.01134, with median 0.01099. Most scales are close
to one another (interquartile range 0.01095–0.01102), so the empirical impact
may be modest; a nearly common rescaling can largely be absorbed by estimated
prior variances. Nevertheless, the current comparison is not a strict
covariance-only ablation. Explicitly use the same column scaling and sparse
prior for both methods and quantify the change before attributing every
difference to covariance adjustment.

Follow-up source review: distinguish this outer option from the inner
`standardize=FALSE` in the whitened SuSiE calls. The inner setting preserves
the coefficient coordinate system and its prior across changing covariance
weights; changing it on every iteration would change predictor-specific prior
scales. It should remain FALSE. The outer option scales X once before
whitening and supports both choices. Commit 7ccf3b1 deliberately introduced
that option with FALSE as its default, without a further explanation in the
commit message. The follow-up Figure 6 analysis preserves dictionary units in
its matched arms and evaluates the outer scaling choice in a paired pilot.

Use the same feature set, baseline subtraction, dictionary, L, effect prior,
and comparable credible-set reporting for a small factorial comparison:

1. Control-mean-centered response + ordinary SuSiE.
2. The same response + susieLMM using training DMSO covariance.
3. Control-PC correction + ordinary SuSiE, including the released 30-PC rule.
4. Released RNA Fingerprinting as the end-to-end practitioner comparator.

The current raw construction sums SCT residuals without explicitly
subtracting the gene-wise DMSO mean. Global SCT centering and a regression
intercept do not equal subtracting this gene-specific baseline. Test the
simple mean correction before assigning the whole benefit of the pipeline's
preprocessing to PC removal. Distinguish the released response-only PC
operation from a formal nuisance-covariate regression, which projects both
the response and dictionary into the same residual subspace.

Then, if the model ablation is promising, integrate the covariance-aware
regression into a common mapping workflow and compare model choice with and
without screening/uncertainty/filtering. Applying the pipeline's univariate
Bayes-factor recalibration unchanged after an LMM fit would not be valid;
its uncertainty propagation must respect the covariance-aware likelihood.

### 2. Make recovery at matched null error the primary test

Build held-out DMSO pseudobulk queries and pass them to every method as
pseudo-treated queries. Do not use the wrapper's automatic control label as
the null test. Their cells must be excluded from the control mean, PC basis,
covariance estimation, and feature selection. Respect biological
replicates/wells when available, and match the treated query cell-count range
(currently 6–283 cells; median 205). Splitting cells is useful technical
validation, but is not independent biological replication.

Measure the fraction of null queries with any credible set, mean number of
null credible sets, and score distributions. Choose thresholds on separate
calibration controls; report known-positive recovery and credible-set
resolution at the same held-out null call rate, e.g. 5%. This would directly
test the claim **more genuine signal at the same false-positive burden**.

The Jost experiment already supplies known perturbation identities. The
pipeline's lack of exposed raw PIPs does not prevent comparison of target
coverage by returned credible sets, fraction correctly assigned, assignment
precision, abstention, and credible-set size. Restrict eligibility identically
to targets present in the dictionary and weight targets/donors/replicates
appropriately rather than treating thousands of cells as independent studies.

For a chemical-specific test with known truth, inject prespecified sparse
fingerprint signals into held-out empirical DMSO backgrounds over a fixed
effect grid. Include dictionary uncertainty, control/kernel mismatch, and
signal directions aligned with control PCs. Pair seeds and inputs. Do not
claim this synthetic test proves real drug mechanisms; it complements the
independent CRISPR validation and annotation analysis.

### 3. Evaluate chemical utility beyond counts and selected examples

Predefine direct target-gene and complex/pathway recovery separately, using
annotations collected independently of method outputs and restricting direct
target analyses to targets represented in the dictionary. A BAP1/HDAC-class
association can be a useful downstream link without BAP1 being the direct
drug target. Keep multi-gene credible sets as alternatives, not multiple
confirmed discoveries, and distinguish joint fingerprints when possible.

Useful secondary endpoints are precision/recall across confidence thresholds,
recovery per independent compound or target class, coherent dose trajectories,
and replication across wells/cell splits or another screen. Posterior-weighted
gene-set similarity and signed agreement can complement binary set overlap.
These need a consistent score extraction protocol for all methods. Broad
recurrent genes should be assessed systematically against annotation and
recurrence baselines, not labeled false because they span many drug classes.

Audit the 46 compounds added by susieLMM using this independent evidence.
That is the concrete opportunity for an additional-utility claim. Do not
choose thresholds, target lists, classes, or doses after looking for a win;
use exploratory results to specify a fresh held-out test.

### 4. Improve numerical and covariance diagnostics before rerunning

Of 752 saved susieLMM fits, 224 (29.8%) have a variance ratio at the 1e6
upper boundary. The primary covariance shrinkage intensity is 0.87716:
Sigma_hat = 0.87716 I + 0.12284 R. Therefore a boundary ratio does not mean
almost all residual covariance is strongly correlated. In V, the contribution
of R as a fraction of total diagonal variance is at most 0.12284. The earlier
seven-condition upper-bound sensitivity was reassuring but does not establish
stability for all 224 cases. Assess prediction/call stability under reasonable
kernel regularization, mean subtraction, and boundary settings without tuning
against annotated targets.

The saved worker records only the final inner SuSiE convergence flag, not
whether the outer LMM updates met their stopping criterion. The wrapper also
suppresses inner/final warnings. Thus the saved TRUE flags establish final
conditional-refit convergence, not complete joint optimization convergence or
absence of internal warnings. Save outer iteration history, stopping reason,
boundary status, and diagnostics. Also save PIPs, posterior mean coefficients,
credible-set membership/coverage/purity, and evidence scores. The current
compact results cannot support a posterior-threshold analysis without refits.

Finally, cell-level control correlation transfers to a pseudobulk up to scale
under independent identically distributed cells. This is an assumption to
check, especially with treatment-induced state changes, gene-wise variance
differences, and shared-well effects. Summing rather than averaging alone is
not necessarily a problem because fitted scales can absorb a global factor.

## Recommended manuscript direction

Retain the chemical comparison as evidence of selective mapping and
complementarity, with its precision–recall qualification. For a stronger
methods claim, lead with a matched-input, independently calibrated test of
signal recovery at fixed null error. The potential advance is a better
regression component for RNA fingerprinting, including a possible improvement
inside the full pipeline. The current analyses do not yet show that combined
workflow is better.

Do not retain the obsolete 37.0% versus 29.6% superiority statement in the
abstract. Until further validation, an accurate description is that susieLMM
improves annotation-based precision and average precision over ordinary SuSiE,
while mapping more compounds than the released pipeline at lower precision.

## Reproduction

Analysis code: `audit_section35.py` and `audit_input_scale.R` in this directory.
Completed Slurm jobs: 21340421 (initial metrics), 21340515 (final metrics),
21340513 (installed-default and input-scale checks). The final metrics job used
one CPU and approximately 25 MB RSS; the input inspection used about 2.2 GB.

All detailed outputs, input hashes, bootstrap definitions, and provenance are
in `/cv/scratch/u/chub9/susielmm/section35_audit_20260911/`. Primary inputs are
the full-object-SCT three-method mapping table and fit diagnostics; the
3,000-gene mapping table supplies the feature-selection sensitivity. The
audit independently matches all primary corrected pair counts and AP values,
and reproduces all three obsolete concordance values for diagnostic purposes.
