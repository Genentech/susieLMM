# Supplementary Table 1: chemical perturbation mappings

`Supplementary_Table_1_All_Drugs.csv` contains the four-method comparison
adopted in manuscript section 3.5 and Figure 6, updated on 2026-09-29. It retains the
original 752 rows (188 compounds at 10, 100, 1000, and 10,000 nM), drug names,
doses, and row order. Vehicle controls are excluded.

## Columns and notation

- **susieLMM Discoveries:** re-run using DMSO-mean-corrected pseudobulk
  responses and a shrinkage covariance matrix from DMSO controls, divided by
  its mean diagonal.
- **SuSiE Discoveries:** re-run using the same DMSO-mean-corrected responses.
- **PC-SuSiE Discoveries:** SuSiE after additionally removing 30 DMSO-control
  PCs from the response. This is the user's “susie-PC” comparator; the
  manuscript calls it PC-SuSiE. The dictionary is not PC-projected.
- **RNA Fingerprinting Discoveries (filtered pipeline):** the released
  pipeline's final `all_credible_sets.rna_fingerprinting` output, including
  its default preprocessing, screening, uncertainty propagation, evidence
  and credible-set filters, and joint-fingerprint processing.

Each parenthesized group is one returned set. ` | ` separates members;
`; ` separates sets. Members and sets are sorted alphabetically for display.
A blank discovery cell means the completed analysis returned no set, not
missing data or a failed fit. The three regression methods use nominal 95%
credible sets, with `L=20` and `standardize=FALSE` (susieR 0.16.6;
susieLMM 0.0.18).

**RNA Fingerprinting does return credible sets**, so its assignments can be
included in this layout. However, these are final, filtered pipeline groups,
not unfiltered SuSiE posterior outputs. The released code constructs sets
at 0.95 coverage and then post-processes them. In particular, it expands
joint fingerprints into member genes before reporting the final groups;
this output does not retain the distinction between members of a joint
fingerprint and alternative individual fingerprints. Thus, the pipe notation
denotes group membership, and should not be read as proving that all pipeline
members are mutually exclusive alternatives. Equal table formatting does not
establish equal coverage calibration or directly comparable posterior objects.
These are transcriptomic mappings, not verified direct drug-binding targets.

## Provenance and verification

The current susieLMM column is reconstructed from the 752 saved fits in
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/covariance_real_results/`.
The input covariance was estimated with `corpcor::cov.shrink` from DMSO
profiles and normalized by its mean diagonal. No models were refitted
for this table update.

The other three method columns are unchanged. They were checked against
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/covariance_comparison/summary/mappings.csv`
by drug and dose, preserving all 752 original rows and their order.
SuSiE and PC-SuSiE originate from `results/fit_*.rds` and `pilot/fit_*.rds`
in the same revision directory. RNA Fingerprinting originates from
`/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/official_pipeline.rds`,
using source commit `4004c8d04c41cdccff22b982411121cc574d5ed1`.

Update/audit job **22608433** passed on 2026-09-29. All 752 susieLMM fits
converged. The update changed 196 susieLMM entries relative to the previous
table and zero entries for the other methods. susieLMM returns at least
one set for 120 conditions (59 compounds), with 330 sets in total.
Its mappings give 273 predicted drug pairs, including 152 annotation-positive
pairs: precision 55.68% and recall 15.53%. All four methods reproduce the
adopted Figure 6 pair counts. The BAP1 and SUDS3 susieLMM counts also
match Figure 6 (47 and 25 conditions).

`Supplementary_Table_1_All_Drugs_validation.csv` reports the audited counts
and changes relative to the previous table. The previous table, validation,
and README are archived under
`/cv/scratch/u/chub9/susielmm/supplement_revision_20260929/` with `.before`
suffixes. `Supplementary_Table_1_Changes.csv` and
`Supplementary_Table_1_Changes.json` retain the historical 2026-09-12
preprocessing comparison; they do not describe this latest update.

The reproducible update script is
`real_data_examples/supplement_revision/update_table.R`. Submit it through
Slurm with the repository path and an existing scratch output directory
as its two arguments. It validates the saved fits and all four methods'
Figure 6 pair counts before writing the table.
