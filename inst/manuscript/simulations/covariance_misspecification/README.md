# Covariance misspecification supplement

The supplemental figure follows Figure 2's layout: four covariance structures,
power and empirical FDR rows, and sigma_g2 = 0.1, 1, 4, 10 on the x-axis.
Only susieLMM is shown; curves denote kappa = 0, 0.25, 0.5, 0.75, 1.

For each of 100 replicates, fit with

    Sigma_fit = (1 - kappa) * Sigma_true + kappa * Sigma_true[perm, perm]

The same permutation is used across architectures, variance levels and kappa
within a replicate. Its separate seed (100000 + replicate) does not alter the
simulation RNG. X, beta, structured noise and independent noise come from the
unchanged Figure 2 generator; y is identical across kappa. Both variance
components are estimated for structured covariances; Identity uses the package's
ordinary-SuSiE fallback with sigma_g2=0 by convention. The entire 8000-fit grid
is recomputed.

This tests structural misspecification, not finite-control sampling error.
All input matrices are positive definite with diagonal one. Frobenius error
from the true covariance grows linearly with kappa. The fully permuted endpoint
preserves eigenvalues but misaligns correlations with row identities. Intermediate
mixtures need not preserve eigenvalues. Identity is invariant for every kappa.

Settings match Figure 2: n=p=1000, 100 blocks of 10, rho=0.7 for Block,
10 causal effects from N(0,1), sigma_e2=1, L=20, standardize=FALSE,
one inner update, 100 outer iterations, 1000 final SuSiE iterations,
susieR 0.16.6 / susieLMM 0.0.18. Native 95% credible sets and the same purity
filter are used. Power counts covered causal predictors; replicate FDP is
false sets / max(1, total sets), and empirical FDR averages FDP over replicates.
Points are means; ribbons are +/- one replicate SD, matching Figure 2.
Completed convergence-flagged fits are retained and reported; missing/error
outputs block aggregation. No selective removal of replicates.

Run artifacts, native credible sets/PIPs/histories, permutation vectors,
session information, frozen code and scheduler logs:
`/cv/scratch/u/chub9/susielmm/covariance_misspecification_20261019/`.
`generator.R` copies only the original Figure 2 generator/metric functions;
the pilot independently verifies their bodies and generated inputs match.

Use `submit.sh` from a login node to launch the full workflow in a fresh
MISSPEC_RUN_DIR. All analysis runs under Slurm; no array concurrency cap.
The four-task pilot gates the remaining 396 tasks; finish.sh audits all outputs
and plots only after the grid is complete. `COMPLETE` indicates finished output,
whereas `PILOT_OK` only indicates pilot validation.

To redraw from summary.csv inside a scheduler allocation:

    Rscript inst/manuscript/simulations/covariance_misspecification/plot.R

The PDF is `inst/manuscript/figures/covariance_misspecification.pdf`.

## Completed run (2026-10-19)

Pilot 23696682, pilot audit 23696708, full array 23696710, and aggregation/plot
23696711 completed. All 8000 outputs passed the credible-set recount and full
grid audit; every Identity fit agreed exactly across kappa. All 1600 kappa=0
conditions exactly matched the historical Figure 2 power, FDP and CS counts.
All final SuSiE fits converged. Three outer-limit flags were retained, all at
kappa=1: Block replicate 16/36 at sigma_g2=10, AR1 replicate 36 at sigma_g2=1.

At sigma_g2=10, FDR for kappa=0 / 0.5 / 1 was 0.00143 / 0.00325 / 0.54268
(Block), 0 / 0.00450 / 0.08073 (ER), and 0 / 0.01311 / 0.27422 (AR1).
Power varied much less across kappa. These results characterize this specific
misspecification path; they do not establish robustness to arbitrary errors.
The PDF/PNG was visually inspected and added to the supplement. Raw simulated
fit outputs stay in scratch; only the aggregate summary is retained here.
