# Additive perturbation experiment

The original experiment began with a
20-replicate-per-target pilot, followed by a fresh 200-replicate evaluation
once numerical validity and useful signal ranges have been checked. Runs
use Slurm account/QoS aibt/aibt, one CPU per worker, with no manual array cap.

## Fixed choices

- Same 30-gene network and normalized innovation covariance as the baseline
  example. X = -(I-B)^(-1) contains exact expected unit-input-reduction
  fingerprints, with genes in rows and candidate targets in columns.
- Each query has zero or one true target; all regression fits use L=3.
  Single-target signals have expression RMS 0.25, 0.5, or 1.0; all 30 targets
  are represented equally. Positive coefficients on X represent suppressive
  input interventions, but the fitting methods are not constrained by sign.
- Background covariance C_h = h Sigma + (1-h) I, with h = 0, 0.5, 0.8.
  Average residual variance stays one. Underlying network and independent
  noise draws are paired across h, and query noise is paired across effect
  amplitudes. All methods receive identical queries.
- Independent datasets of 1,000 training controls, 1,000 null calibration
  profiles, and 1,000 evaluation nulls per h. The covariance estimator is
  corpcor::cov.shrink, including variance shrinkage; its shrinkage intensity
  and matrix error are recorded. No query is used to estimate covariance.
- The primary regression experiment uses the known zero mean: intercept=FALSE,
  standardize=FALSE, with no across-gene centering. Pearson uses conventional
  across-gene centered correlation, scored by its absolute value.
- Native susieLMM always centers across genes internally. Its results and an
  additional centered ordinary-SuSiE comparator are implementation sensitivities,
  not an otherwise identical version of the known-mean experiment. The package
  source is not modified.

## Methods

1. Pearson: absolute correlation with each reference column.
2. SuSiE: ordinary regression, estimating residual variance from the query.
3. SuSiE + control covariance: whiten X and y using the full estimated total
   control covariance, and fix the transformed residual variance to one.
4. SuSiE + oracle covariance: same operation with the true C_h.
5. SuSiE + diagonal covariance: use diag(C_h), retaining true marginal
   variances but discarding correlations.
6. SuSiE + control variance: use mean(diag(estimated C_h)) I. This extra
   comparator isolates covariance information from control-derived overall
   noise-scale information; it was added before examining pilot outcomes.
7. SuSiE (centered): ordinary SuSiE with an intercept, estimating variance.
8. susieLMM (native): current repository source, with the estimated total
   control covariance normalized by its mean diagonal, and estimated variance
   components. This kernel already includes independent noise; its fitted
   components should not be interpreted as estimates of the generating h.

All SuSiE fits use uniform prior weights, estimated prior variances, L=3,
and nominal 95% credible sets with the package purity threshold 0.5. The
fixed-covariance comparisons use whitening in the original coefficient
coordinates; columns are not standardized after whitening. Reported native
credible sets use the relevant fit's design geometry, which differs after
whitening. They are secondary to the common calibrated target-call endpoint.

## Numerical validation and failure handling

Preparation verifies the saved covariance, exact whitening, Gaussian quadratic
form equivalence, and signal RMS. It exercises null and nonnull fits at all h
values. The h=0 oracle and diagonal fits must agree. The workflow pins susieR
0.16.6, using the saved manuscript library by default. GENE_NETWORK_RLIB may
point to another existing library containing that same version.

The first fit allows 100 iterations, retrying once with 1,000 if it fails its
stopping criterion. Native susieLMM additionally requires its recorded variance
components to meet its relative-change criterion (1e-4). This does not assert
a global joint optimum. Native internal warnings are suppressed by the public
function; external warnings, retries, iteration counts, and errors are saved.

Aggregation requires complete query/method coverage and valid primary-method
fits. If a native/centered sensitivity has unresolved fits, its entire h group
is omitted from performance summaries and the failure count is retained;
successful cases are not silently selected for evaluation.

The review script additionally provides worst-case performance bounds for all
queries, including unresolved fits. Missing calibration scores are replaced by
0 or 1 to bound the threshold; missing evaluation outcomes are treated as
incorrect/correct or no-call/call to bound rates. These are identification bounds
for unresolved fits, not confidence intervals. They allow a nearly complete
native comparison to be assessed without discarding its failures. This reporting
extension was added after the pilot detected one native outer-stopping failure.

## Endpoints

For each method and h, use independent calibration nulls to set thresholds on
maximum absolute correlation or maximum PIP. For a target null-call rate q,
the threshold is order statistic ceil((n+1)(1-q)) and a call requires strictly
exceeding it. Ties can make calling conservative; q=0 and q=1 explicitly mean
no calls and all calls. Actual evaluation-null rates are plotted rather than
assuming they equal calibration targets. A score tie for top rank is broken by
the lowest gene index, consistently across methods; complete ties are reported.

Metrics include correct and incorrect target calls, top-one accuracy, target
rank, null any-CS rate, any-CS target recovery, false sets per query, mean
per-query FDP (zero with no sets), pooled false-set fraction, and set size.
Pearson has no credible sets. A nominal 95% CS is not a 5% null-call guarantee.
Target-role summaries separate roots, intermediates, and leaves.

Paired bootstrap intervals resample noise replicates within target, keeping the
30 targets equally represented. They condition on the fixed network, training
controls, and calibration thresholds, and are pointwise, not simultaneous.
Intervals compare recovery at the 5% calibration target; actual held-out false
call rates can differ, so recovery curves must also be consulted.

The illustration is explicitly selected: at h=.8 and RMS=.5, take the first
query in target/replicate order where covariance-adjusted SuSiE uniquely ranks
the true target first and exceeds its 5%-calibration threshold, while ordinary
SuSiE ranks a different gene first. Report the frequency of this event.
The calling/unique-rank requirement was added during pilot visual review to
exclude all-zero PIP vectors that would "rank" G01 first by index alone. No
quantitative endpoint or fit was changed by this illustration correction.
If no such case exists, show the first query and do not claim a disagreement.
The null illustration is always the first evaluation null, without selection.

## Reproduction

The transferred workflow uses the two commands in README.md to regenerate
baseline data, the original evaluation and fine grid, then Main/Supplementary
figures. It uses the original evaluation seed 20261023 and 200 replicates per
target, with no parameter changes after the pilot. The launcher uses 100-query
chunks for the original evaluation and 1,000-query chunks for the fine grid;
chunk size does not change the statistical calculation.

The original evaluation jobs were 23780464, 23780466 and 23780515, followed by
layout-only rerender 23781595. Pilot review retained RMS 0.25, 0.5 and 1.0.
Frozen plotting inputs and source hashes accompany this transfer. Full runs
freeze scripts and the two package R source files, record session information,
and use success dependencies. Large outputs remain local under runs/.
No adopted manuscript figure is replaced.
