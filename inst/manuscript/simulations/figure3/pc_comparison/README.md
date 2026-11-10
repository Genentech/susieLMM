# Figure 3 with response-only PC-SuSiE

This comparison adds the 30-control-PC SuSiE arm described in manuscript
Section 3.5 to the existing Figure 3 simulation. It does not change the
manuscript or overwrite `figures/Figure3.pdf`.

`simulation.R` preserves the original generator and credible-set metrics
from the commit recorded in its header, exposing the same 1,000 independent
query controls used to estimate susieLMM's correlation input. The controls
are centered by gene without scaling, and their leading 30 PC loading
vectors form U. SuSiE receives `y - U %*% crossprod(U, y)` and the unchanged
X. The simulated baseline mean is known to be zero, so no estimated
control-mean subtraction is added. All regression settings match the
original ordinary-SuSiE arm: susieR 0.16.6, L=20, max_iter=500, and default
standardization, intercept, prior estimation, and credible-set filtering.

The control matrix is identical across effect ranges and variance levels
within each seed/prevalence. Its PC basis is computed once and reused, with
a separate PCA seed and iterative-SVD tolerance 1e-8. `prcomp_irlba` emits
an informational warning explaining that `tol` controls SVD convergence
rather than rank selection; these messages are retained in the job logs.

Every condition reproduces the original ordinary-SuSiE credible-set metrics,
null-nuisance PIP summaries, and residual variance before fitting PC-SuSiE.
Control shrinkage intensity and the two kernel-similarity diagnostics are
also verified. The original four methods are read from
`results/figure3_susier0166/`; aggregation checks their means and SDs against
`original_summary.csv`, preserved from the same source commit.

Run from the repository root using Slurm:

```sh
mkdir -p inst/manuscript/simulations/results/figure3_pc_susie_30/logs
sbatch --array=1-100 \
  --output=inst/manuscript/simulations/results/figure3_pc_susie_30/logs/array-%A_%a.out \
  inst/manuscript/simulations/figure3/pc_comparison/job.sh
# Replace ARRAY_JOB_ID with the returned job ID.
sbatch --dependency=afterok:ARRAY_JOB_ID \
  --output=inst/manuscript/simulations/results/figure3_pc_susie_30/logs/aggregate-%j.out \
  inst/manuscript/simulations/figure3/pc_comparison/aggregate_job.sh
```

Outputs are `Figure3_with_PC_SuSiE.{pdf,png}`, all 1,600 PC-fit diagnostics,
the combined 8,000 fit-level performance records, an 80-cell mean/SD summary,
and `validation.txt`, under `results/figure3_pc_susie_30/`. Ribbons show one
standard deviation across 100 replicates. No PC-count tuning is performed.

## Completed run (2026-09-28)

Pilot job 22532941 covered seed 1, array 22533040 covered seeds 2--100, and
aggregation job 22533082 completed successfully. All 1,600 PC fits converged
without SuSiE fitting warnings. All 1,600 baseline reproduction checks
passed, and all 64 original aggregate cells matched within 1e-12.

At sigma_g2=10:

| q | Effects | PC-SuSiE power | PC-SuSiE FDR | susieLMM power | susieLMM FDR |
|---|---|---:|---:|---:|---:|
| 0.05 | Weak | 0.172 | 0.07083 | 0.277 | 0.00950 |
| 0.10 | Weak | 0.172 | 0.12000 | 0.259 | 0.00333 |
| 0.05 | Moderate | 0.668 | 0.02116 | 0.843 | 0.00100 |
| 0.10 | Moderate | 0.643 | 0.03090 | 0.813 | 0.00091 |

These results evaluate the fixed 30-PC response-only rule; they do not
establish performance for other PC counts or projection of both X and y.
