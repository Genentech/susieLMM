# Targeted susieR 0.16.6 chemical-screen check

This workflow reruns the seven drug-dose regressions that account for the
Figure 6C recurrence-count deficits for BAP1 (one pair), SUDS3 (two pairs),
and BCR (four pairs). The original checked-in table reported each target in a
SuSiE credible set but not in a susieLMM credible set.

The old cluster's processed input is unavailable on Converge. The preparation
job reconstructs it from the public sci-Plex K562 RDS (GEO GSM4150378) and the
released GWPS RNA Fingerprinting dictionary, following
`RNAFingers2chemicals.Rmd`. Large inputs and results are written outside Git to
`/cv/scratch/u/chub9/susielmm/chemical_susier0166_check` by default.

The fits require exactly susieR 0.16.6 and susieLMM 0.0.18 and record package
versions, input hashes, warnings, convergence, target PIPs, credible-set
membership, and variance estimates.

The completed targeted rerun and its interpretation are recorded in
[`RESULTS.md`](RESULTS.md).

Submit with:

```sh
sh inst/manuscript/real_data_examples/chemical_susier0166_check/submit.sh
```
