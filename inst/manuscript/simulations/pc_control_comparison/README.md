# PC-SuSiE additions to Figures 2 and 4

The accepted Figure 3 comparison uses 30 control PCs and projects only y.
These extensions use the same rule, L=20, susieR 0.16.6, and the original
standardize=FALSE fitting settings (1000 iterations for Figure 2, 5000 for
Figure 4). Each condition uses 100 paired replicates.

Unlike Figure 3, the original Figure 2/4 simulations had no control samples.
We generate 1000 independent control profiles from N(0,Sigma) with a separate
seed for each replicate and covariance condition. PCA centers genes without
scaling them, uses 30 components with SVD tolerance 1e-8, and is shared across
the four variance levels. The simulated baseline mean is known to be zero.
Control generation and PCA cannot change the original simulation RNG stream.
The Identity setting also uses the fixed 30-PC rule, without special tuning.

The original susieLMM comparator receives the true covariance, whereas the
PC basis is estimated from finite controls. This is an information difference
to disclose when interpreting the plots; no oracle-PC analysis is performed.

Generator helpers and aggregate baselines were preserved from the commit
recorded in the generator source headers. Figure 4 keeps the original full
Cholesky construction and RNG draw order. Both workers reproduce ordinary
SuSiE from the saved data at every condition before fitting the new method.
Figure 2 additionally checks causal effect magnitude and residual variance.

Original four-method means/SDs are retained. Figure 4 retains its original
85-seed SuSiE-inf denominator; PC-SuSiE and the other methods use 100 seeds.
Dependent aggregation validates the complete grid and convergence, renders
PDF/PNG candidates, then atomically replaces the manuscript Figure2/4 files.
Old PDFs/PNGs are backed up in the corresponding results directory.

Results and logs: `../results/figure2_pc_susie_30/` and
`../results/figure4_pc_susie_30/`. Neither contains patient or real-data records.
The result directories are ignored by Git. Job IDs are recorded in
`submitted_jobs.tsv` beside these scripts.

Run `job.sh 2` or `job.sh 4` via sbatch with array task IDs 1--100, then
`job.sh 2 aggregate` or `job.sh 4 aggregate` with an afterok dependency.
Use one core/4GB for Figure 2 and four cores/32GB for Figure 4. Each array is
gated by a full seed-1 job so failure of input reproduction blocks the
remaining work and figure promotion.

Do not add array concurrency caps; the cluster scheduler manages concurrency.
On 2026-09-28, the manually imposed cap was removed from live array 22533787
with `ArrayTaskThrottle=0`. Figure 2 array 22533784 had already completed.
