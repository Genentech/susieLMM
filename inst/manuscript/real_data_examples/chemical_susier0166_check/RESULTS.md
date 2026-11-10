# Targeted chemical-screen rerun results

## Conclusion

The Figure 6C deficits are unchanged with the corrected `susieR 0.16.6`.
For all seven original SuSiE-positive/susieLMM-negative drug-dose pairs that
account for BAP1 (one), SUDS3 (two), and BCR (four), the full credible-set
lists from both methods exactly matched the checked-in supplementary table.
The earlier `susieR 0.16.0` regression therefore does not explain these seven
missing susieLMM calls.

This was a targeted check, not a rerun of all 752 drug-dose fits. It directly
tests the seven pairs responsible for the 1/2/4 recurrence-count differences,
but it does not recalculate screen-wide counts or test for new calls in the
other 745 fits.

## Target results

| Target | Drug | Dose (nM) | SuSiE PIP | susieLMM PIP | SuSiE CS | susieLMM CS |
|---|---|---:|---:|---:|:---:|:---:|
| BAP1 | Trichostatin A (TSA) | 1,000 | 0.977 | 0.254 | yes | no |
| SUDS3 | CUDC-907 | 10,000 | 0.998 | 0.894 | yes | no |
| SUDS3 | Droxinostat | 10,000 | 0.988 | 0.173 | yes | no |
| BCR | Bosutinib (SKI-606) | 10 | 0.958 | 0.205 | yes | no |
| BCR | Crizotinib (PF-02341066) | 1,000 | 0.999 | 0.837 | yes | no |
| BCR | Dasatinib | 10,000 | 0.989 | 0.597 | yes | no |
| BCR | Trametinib (GSK1120212) | 10 | 1.000 | 0.177 | yes | no |

All 14 method fits converged without warnings.

## Variance-fit caveat

For six of the seven susieLMM fits, `sigma_g2 / sigma2` was approximately
`1e6`, the optimizer's upper boundary. The BAP1/TSA ratio was approximately
3.10. A focused sensitivity analysis increased the upper boundary to `1e8`.
All seven complete credible-set lists and target calls remained identical, and
the largest absolute target-PIP change was `5.81e-7`. Thus the `1e6` numerical
cap did not cause the missing calls; the six fits prefer the limiting model
with essentially no additional `I` component beyond the covariance already
contained in `Sigma`.

The variance ratio should not be interpreted literally as the fraction of
correlated residual variation in this analysis. `corpcor::cor.shrink` estimated
a shrinkage intensity of 0.8787, so the fitted matrix can be written as
`Sigma_hat = 0.8787 I + 0.1213 R`. Most diagonal variation is therefore already
inside `Sigma_hat`, making `sigma_g2` and `sigma2` weakly separable. The stable
boundary is not a numerical failure, but its prevalence and sensitivity to the
covariance estimator should be checked screen-wide before making a strong
claim about selective suppression rather than general conservatism.

## Reproduction record

- Data-preparation job: `20836320` (completed; 9 min 13 sec)
- Seven-fit array: `20836321` (all seven tasks completed; 7 min 40 sec to
  9 min 14 sec per task)
- Aggregation job: `20836322` (completed; 8 sec)
- Delta-bound sensitivity array: `20836921` (all seven tasks completed)
- Package versions: `susieR 0.16.6`, `susieLMM 0.0.18`
- Processed-input SHA-256:
  `c2a3aaf199f8b67f2446ff3a417895c82d58f2bfe0d11680cb37348b0af4e365`
- Detailed scratch outputs:
  `/cv/scratch/u/chub9/susielmm/chemical_susier0166_check`

The old cluster input was unavailable. `prepare_data.R` reconstructed the
processed analysis object from the released GWPS RNA Fingerprinting dictionary
and the public sci-Plex K562 object, following `RNAFingers2chemicals.Rmd`. It
produced 752 drug-dose responses and 7,720 residualized overlapping genes.
