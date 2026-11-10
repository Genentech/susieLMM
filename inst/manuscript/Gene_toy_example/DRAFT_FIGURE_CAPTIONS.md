# Draft Main Figure

**Network wiring creates background covariance that can affect perturbation identification.**
**(A)** A fixed linear Gaussian structural equation model connects 30 genes in
three ten-gene modules. Arrows show activating effects; red blunt-ended links
show inhibitory effects. Independent intrinsic fluctuations propagate through
the specified network, producing population covariance Σ = A D Aᵀ, with
A = (I − B)⁻¹ and diagonal innovation covariance D. The topology is illustrative,
not inferred from biological measurements.
**(B)** Known population covariance and empirical sample covariance from the
first 25, 50, and 100 cells of one saved 1,000-cell baseline draw (seed 42).
The four heatmaps have identical gene order and a common color scale. Empirical
matrices are centered within each nested subset and divided by n−1; there is
no shrinkage or gene-wise rescaling in these heatmaps. Sampling error need not
decrease at every step in a single realization. This covariance visualization
does not infer directed regulatory edges.
**(C)** Empirical false-discovery fraction among calibrated top-target calls
for Pearson matching and ordinary SuSiE. At each h, false calls comprise
incorrect targets on 6,000
perturbed profiles plus all calls on 1,000 held-out unperturbed profiles; the
denominator is all calls across those 7,000 profiles. This is a pooled empirical
FDR estimate for this fixed 6:1 perturbed:null evaluation mix, not a credible-set
FDR or a quantity invariant to perturbation prevalence. Each method's threshold
is set using 1,000 separate calibration nulls to target a 5% null-call rate;
this does not guarantee 5% FDR. The maximum absolute Pearson correlation or
maximum SuSiE PIP must strictly exceed that method's threshold. A method calls only its highest-scoring target.

The descriptive axis label **“Network-driven gene–gene correlation”** refers
to the generating parameter h in C_h = hΣ + (1−h)I. Mean diag(Σ) = 1, so h is
the fraction of average residual variance attributable to network-driven
fluctuations. It is not a pairwise or mean correlation coefficient. Different
gene pairs can have correlations of different sign and magnitude. Average
total residual variance remains one. Signal RMS is 0.5; every gene is targeted
in 200 replicates per condition. Underlying noise is paired across h values.

No residual covariance estimate is supplied to any method in Main C.

# Draft Supplementary Figure 1

**Baseline expression, additive interventions, and target recovery in the toy network.**
**(A)** Expression deviations for the first 80 of the same 1,000 unperturbed
cells, shown in original draw order without sorting or selection. These cells
have covariance Σ; this baseline illustration does not add independent
measurement noise.
**(B)** A suppressive additive input shift at G01 propagates through the same
network. Node colors show the baseline mean (zero) and the new expected
expression vector μ = −a A e₁, where a makes the response RMS equal to 0.5.
The highlighted node is the intervention target; edges are unchanged.
Background covariance remains Σ. This is a static SEM mean response, not a
simulated time trajectory or a hard knockout. For the inference experiment,
the same additive-shift principle preserves C_h = hΣ + (1−h)I.
**(C)** Correct calibrated target calls as a fraction of all perturbed queries
(left), and the fraction of held-out null queries receiving at least one
nominal 95% credible set before external thresholding (right), at RMS 0.5.
Pearson has no credible sets and therefore no curve in the right panel.
Every credible set on a null query is false, but the null any-set rate differs
from the pooled target-call false-discovery fraction in Main C. Nominal 95%
credible sets do not guarantee a 5% null assignment rate. Credible-set purity
uses each method's fitted design geometry, which changes after whitening.
**(D)** Correct calibrated target-call rates versus actual held-out null-call
rates for three signal strengths (rows: RMS 0.25, 0.5, 1) and three network
fractions (columns: h=0, 0.5, 0.8). Thresholds are separately calibrated for
each method using 1,000 independent nulls at target rates 0, 0.005, 0.01, 0.02,
0.05, 0.1, 0.2, 0.4, 0.6, 0.8, and 1. Filled points mark the 5% calibration
target, while the dotted vertical line marks an actual 5% held-out null-call
rate. Axes display the 0–20% null-call region. Lines connect evaluated
thresholds; no smoothing or monotonicity constraint is applied.

Supplementary inference panels retain Pearson, SuSiE, and **SuSiE + control
covariance**, using their saved fits. Main C shows only Pearson and SuSiE.
Both regressions use the known zero mean, intercept=FALSE, standardize=FALSE,
L=3, uniform prior weights, and estimated prior variance (susieR 0.16.6).
Ordinary SuSiE estimates residual variance per query; the adjusted method
whitens X and y by the estimated total covariance and fixes transformed
residual variance to one. Control covariance is estimated by
corpcor::cov.shrink from 1,000 independent training controls. This fixed
covariance method differs from native susieLMM, which estimates variance
components per query. At h=0, control-derived noise-scale information can
also distinguish it from ordinary SuSiE. Results are conditional on the chosen network,
reference dictionary, effect scaling, controls, and calibration draws. These
figures illustrate a failure mechanism, not universal method superiority.

# Reproduction and status

These are initial figure candidates, not replacements for adopted manuscript
figures. The reviewed copies are `../figure_parts/Gene_toy_main.{pdf,png}` and
`../figure_parts/Gene_toy_supplement.{pdf,png}`. The main uses two methods; the
supplement retains the control-covariance comparator.

Use `reproduce.py jobs NEW_DIRECTORY` followed, after successful simulation
completion, by `reproduce.py figures SAME_DIRECTORY` for full reproduction.
For quick regeneration from the included checksum-verified plotting inputs,
use `render_saved_job.sh` on Slurm, or `render_saved.py` with Python outside
the cluster. See README.md for exact commands and required dependencies.
The common target-call FDR endpoint is a descriptive summary of held-out fits,
with the 6:1 perturbed:null evaluation mix stated explicitly.
