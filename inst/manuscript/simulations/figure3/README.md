# Figure 3 simulation

The active manuscript Figure 3 uses 1,000 genes arranged into 100 independent
programs of size 10 and 1,000 genetic-knockout profiles. The first 50 programs
have within-program correlation 0.7 in every knockout profile. For each
knockout `j`, one profile-level indicator `A_j ~ Bernoulli(q)` switches all 50
generic nuisance blocks between independent genes and within-program
correlation 0.8, with `q = 0.05` or `0.10`. Ten causal knockout columns are
sampled uniformly, independently of `A_j`.

The chemical response is `y = X beta + sqrt(sigma_g2) z + epsilon`, where the
structured query background has identity blocks for the first 50 programs and
correlation 0.8 in the final 50 programs. Each replicate uses 1,000 newly
simulated query controls to estimate the covariance supplied to susieLMM. The
benchmark crosses two nuisance prevalences, two effect ranges, and
`sigma_g2 = 0.1, 1, 4, 10`, with 100 paired replicates per condition. Methods
are ordinary SuSiE, SuSiE-inf (MoM), SuSiE-ash, and susieLMM.

To reproduce the manuscript PDF from the completed aggregate summary, run

```sh
module load CEDAR/2024.04 R/cedar_r4.5_bioc3.22-release
Rscript inst/manuscript/simulations/fig3.R
```

This writes `inst/manuscript/figures/Figure3.{pdf,png}`. The compact
`summary.csv` is the 64-cell mean/SD table from the completed 100-replicate
benchmark. Figure 3 uses the same typography sizes as Figure 2.

To rerun all 1,600 simulation conditions on Slurm and replace both the summary
and figure after successful completion, run

```sh
sh inst/manuscript/simulations/figure3/submit.sh
```

The susieR 0.16.6 rerun used array job `20827281`; after all 1,600 conditions
completed, validation and aggregation job `20829155` confirmed all 6,400 fits
converged with no warnings or errors. Relative to the preserved susieR 0.16.0
summary, mean susieLMM power increased by 0.021 across the 16 simulation cells.
The largest gains were in the weak-effect setting at `sigma_g2 = 10`: power
increased from 0.192 to 0.277 for `q = 0.05` and from 0.196 to 0.259 for
`q = 0.10`. Empirical FDR remained at or below 0.0095 in every susieLMM cell.

Raw outputs are written below the ignored directory
`inst/manuscript/simulations/results/figure3_susier0166/`; its
`previous_summary.csv` preserves the prior aggregate for version comparison.
Historical pilots are retained under `figure3/archive/` for provenance and
are not part of the active manuscript workflow.
