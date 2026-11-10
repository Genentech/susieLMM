# Figure 4 simulation

Figure 4 is the sample-correlation accumulation experiment in Section 3.3.
It uses within-block correlation 0.1, sample sizes 100, 500, 1000, 5000 and
10000, and structured variances 0.1, 1, 4 and 10. The ten block proportions
are 0.40, 0.30, 0.10, 0.10, 0.05, 0.01, 0.01, 0.01, 0.01 and 0.01.
Within each replicate and sample size, the design, causal effects and noise
are paired across structured-variance levels. Data generation uses the true
block covariance. For fitting susieLMM, the worker instead estimates
`S <- corpcor::cov.shrink(t(X))` from the reference profiles and uses
`Sigma_est <- S / mean(diag(S))`. This estimate is computed once per
replicate and sample size and reused across the four variance levels.

The current plot compares four methods. Ordinary SuSiE, SuSiE-ash and
susieLMM use all 100 replicates. SuSiE-inf uses 85: the 15 seeds with at
least one nonconverged condition within 5000 iterations are excluded across
all conditions for that method. The plotting script validates these
method-specific denominators and the replay of the ordinary-SuSiE results.
All 2000 estimated-covariance susieLMM fits produced outputs with converged
inner fits. One fit (replicate 80, n=1000, structured variance 0.1) had an
outer convergence flag; its final output is retained in the figure.

## Replot without saved fits

The completed run has a 160-row aggregate snapshot used by the current figure.
It contains method/condition means, standard deviations and ribbon limits;
it contains no individual fit records. The current snapshot and PDF come from
`/cv/scratch/u/chub9/susielmm/figure4_shrinkage_20261001/`, using
`Figure4_summary.csv` and `figures/Figure4.pdf`. This rerun replaced only the
susieLMM arm and verified ordinary-SuSiE replay in all 2000 conditions.
The updated snapshot is kept outside Git. The older tracked `summary.csv`
contains true-covariance results and is not used for this figure.
Ribbons show mean plus or minus one standard deviation, bounded by [0, 1].
From the repository root, inside a Slurm allocation with the project R
module loaded, run:

```sh
FIGURE4_SUMMARY=/cv/scratch/u/chub9/susielmm/figure4_shrinkage_20261001/Figure4_summary.csv \
  Rscript inst/manuscript/simulations/fig4.R
```

This writes `figures/Figure4.pdf` and `Figure4.png`. With `FIGURE4_SUMMARY`
unset, the script instead validates and aggregates the saved replicate files
from all three result directories below. Existing positional arguments for
those directories and the output PDF remain supported. Raw aggregation
requires the estimated-covariance marker written by the updated worker;
older true-covariance results must be regenerated before using that path.

## Full simulation workflow

The required Slurm arrays are:

1. `array_job.sh`: ordinary SuSiE and susieLMM, writing `results/figure4/`.
2. `additional_methods_array_job.sh`: SuSiE-inf and SuSiE-ash with an
   ordinary-SuSiE replay, writing `results/figure4_additional_methods/`.
   This array covers all 100 seeds; aggregation retains the 85 converged
   SuSiE-inf seeds recorded in `fig4.R` from the original convergence assessment.
3. `ash_completion_array_job.sh`: SuSiE-ash for the remaining 15 seeds,
   writing `results/figure4_ash_completion/`.
4. After all three arrays succeed, `aggregate_job.sh` validates the
   combined outputs and regenerates the four-method figure.

Create each result directory's `logs/` subdirectory before submitting its
array, because Slurm opens the log before executing the script. Submit jobs
from the repository root with the project account/QoS `fdfm_caris_ben`.
The older `submit.sh` and `submit_additional_methods.sh` launch only their
respective portions and assume the other completed results are available
when their dependent aggregation runs. Use the four stages above for a
fresh reproduction. No raw replicate files or job logs belong in Git.
