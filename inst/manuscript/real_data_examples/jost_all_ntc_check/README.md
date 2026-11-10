# All-NTC reproduction check

This is a diagnostic requested by the user, not an independent evaluation or
a replacement for the accepted fivefold manuscript Figure 5. Estimate the
shrinkage correlation from all 2,110 NTCs and evaluate those same NTCs, as in
the original analysis. Reuse the exact 7,559-gene, 4,098-fingerprint dictionary
and normalized NTC responses underlying the fivefold analysis. Do not change
normalization, genes, model size (L=20), or covariance estimator.

`prepare.R` constructs the all-NTC correlation and cached rotations and checks
the installed public susieLMM function against the repository source.
`validate.R` compares the cached fit against the public function for the first
NTC in the original data order, chosen before inspecting the rerun. Only after
that succeeds does `worker.R` evaluate all 2,110 NTCs in 211 chunks of 10.
The cached ELBO updates are shared with the validated three-method workflow;
this comparison does not use the RNA Fingerprinting classifier. Final
warnings, convergence, and any retries are recorded. Expected warnings from
one-iteration inner updates are suppressed as in the existing workflow.
`validate_nonzero.R` additionally checks the first high-PIP and first
intermediate-PIP completed NTC against the public function. These cells are
selected only for implementation validation; every NTC remains in the figure.
Aggregation and the nonzero checks run independently after all fits finish;
both must succeed before concluding that the reproduction check passed.
Run `bash submit.sh` from this directory for the full dependency chain on a
fresh scratch directory. The preparation step refuses to overwrite assets.

`extract_historical.py` recovers both approximate NTC maximum-PIP
distributions from the preserved original vector figure. These values have
no verified cell identities, so historical-to-current comparisons are
distributional. All-NTC-to-fivefold comparisons use verified matched cells.
Original raw fitted objects on the previous cluster are unavailable; matching
the original plotted distribution is not proof of bitwise historical parity.

All compute runs under Slurm account/QoS `fdfm_caris_ben`. Inputs, recovered
per-cell values, fitted PIPs, and identifiers stay in scratch under
`/cv/scratch/u/chub9/susielmm/jost_all_ntc_check`. Only aggregate summaries and
`Figure5_all_ntc_reproduction.{pdf,png}` are written to the repository. The
active manuscript Figure 5 and text are not changed by this diagnostic.

## Completed check (2026-09-12)

Preparation 21354844, initial validation 21355042, all 211 worker tasks in
21355047, nonzero validation 21355461, and aggregation 21355074 completed.
Plotting rerun 21356556 retained the complete violin-density tails; it did not
refit models or change any numerical result.
All 2,110 fits converged without recorded fitting warnings or retries.
Current package versions match the fivefold run: susieLMM 0.0.18 and susieR
0.16.6. Public-function PIP-vector errors were zero for the first NTC,
6.39e-10 for a high-PIP NTC, and 1.16e-12 for an intermediate-PIP NTC.

| Distribution | Mean maximum PIP | Median | Fraction below 0.05 |
|---|---:|---:|---:|
| Original SuSiE | 0.311665 | 0.173162 | 11.90% |
| Original all-NTC susieLMM | 0.113228 | 0 | 83.89% |
| Rerun all-NTC susieLMM | 0.113077 | 0 | 83.89% |
| Fivefold susieLMM | 0.262365 | 0.138856 | 16.92% |

The historical and rerun all-NTC means differ by only -0.000151. The mean
absolute distance between their sorted maxima is 0.000850 (a distributional
comparison, not a cell-paired error). The strong original reduction therefore
reproduces closely, with no evidence of a regression in this fitting path.
Holding out evaluation cells from covariance estimation changes the result
substantially. Reusing the evaluated NTCs gives optimistic null suppression;
the accepted manuscript figure remains the original fivefold analysis.
