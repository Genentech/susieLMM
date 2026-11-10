# Figure 2 simulation

This workflow reproduces the benchmark in Section 3.1 as a direct repeated
extension of Figure 1. It partitions 1,000 rows into 100 independent blocks of
size 10, constructs the Identity, exchangeable Block (`rho = 0.7`),
Erdos-Renyi, and AR1 covariance architectures, and runs ordinary SuSiE,
SuSiE-inf (MoM), SuSiE-ash, and susieLMM at
`sigma_g2 = 0.1, 1, 4, 10`. Each condition has 100 replicates and uses 95%
credible sets to calculate power and empirical FDR.

Within an ER block, edges are present independently with probability 0.9,
edge magnitudes are `Uniform(0.3, 0.9)`, and edge signs are products of
independent node signs. The node-sign construction permits positive and
negative correlations while retaining a coherent program direction. Using
independent signs for every edge caused cancellations and made the small ER
blocks behave nearly like Identity after positive-definite regularization.
The positive-definite eigenvalue floor can be varied for sensitivity analyses
with `FIGURE2_ER_MIN_EIGENVALUE`; the accepted manuscript run used `0.01`.
Paired 100-seed sensitivity array `20809816` compared this setting with the
original `0.1` floor. At `sigma_g2 = 10`, lowering the floor increased SuSiE
FDR from 0.053 to 0.071 while susieLMM FDR remained zero. Aggregation job
`20810013` promoted the new ER results and regenerated the manuscript figure;
the original replicate files remain in the ignored
`results/figure2_er_floor010_archive/` directory.

The Block branch uses the same 100-by-10 covariance generator as Figure 1.
Ten causal effects are independently drawn from `N(0, 1)`. The same `X`,
effects, unit-scale structured background, and independent noise are reused
across the four variance levels within a replicate. susieLMM is given the true
simulated covariance but estimates both variance components.

To reproduce the PDF from the checked-in aggregate summary, run from any
working directory:

```sh
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
Rscript inst/manuscript/simulations/fig2.R
```

This writes `inst/manuscript/figures/Figure2.pdf`.

To rerun the complete simulation and replace both `summary.csv` and the PDF
after all 100 array tasks succeed, run:

```sh
sh inst/manuscript/simulations/figure2/submit.sh
```

Raw outputs and logs are written under the ignored directory
`inst/manuscript/simulations/results/figure2/`.

The four-method susieLMM 0.0.18 reproduction used array job `20825931` and
dependent aggregation job `20825932`. All 6,400 fits converged without errors.
The 400 recorded warnings are all the intentional Identity-fallback notice
(100 replicates by four variance levels); no structured-covariance fit warned.

The worker defaults to 1,000 final SuSiE iterations and
`inner_max_iter = 1`. susieLMM 0.0.18 detects an Identity covariance, for
which the two variance components are not separately identifiable, and uses
its ordinary-SuSiE fallback; consequently the Identity curves agree up to
numerical precision. Earlier paired 20-seed pilots had tested
`inner_max_iter = 1, 5, 10`, but increasing the iteration count did not resolve
the discrepancy produced by the previous non-identifiable LMM fit. The worker
records the effect distribution, iteration setting, package versions,
variance estimates, and paired PIP differences in every replicate file. These
settings can be overridden with
`FIGURE2_BETA_MODE`, `FIGURE2_BETA_SD`, `FIGURE2_INNER_MAX_ITER`, and
`FIGURE2_SUSIE_MAX_ITER`. ER sensitivity runs may additionally set
`FIGURE2_ER_MIN_EIGENVALUE`; the worker atomically replaces only that seed's
replicate file.

The Figure 2 plot places the four `sigma_g2` values at equally spaced x-axis
positions. Both Power and Empirical FDR range from 0 to 1 so that the high FDR
of SuSiE-ash remains visible rather than being clipped.
