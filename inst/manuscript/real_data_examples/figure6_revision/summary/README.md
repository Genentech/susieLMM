# Aggregate plotting inputs

These tables were copied from the completed analysis under
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/summary/` on 2026-09-12.
CSV line endings are LF. Only primary-comparison rows are retained; their
field values are unchanged.

On 2026-09-12, `n_hdac_conditions` was added to the recurrent-gene table
after checking all 32 original gene/method counts against the saved mappings
(Slurm audit 21409485). It counts assignments whose compound has a
case-normalized, comma-separated `HDAC` target token. Every BAP1 and SUDS3
assignment meets this criterion under all four methods. `plot_descriptive.R`
reproduces the added column. BCR remains in the table but is omitted from
the grouped main panel and discussed in the drug-specific supplement.

Figure 6 reads `target_retrieval.csv`, `descriptive_outcomes_by_dose.csv`,
and `descriptive_recurrent_genes.csv`. The five-drug supplementary renderer
reads `descriptive_five_drug_pips.csv`. `paired_compound_bootstrap.csv`
records the uncertainty summaries reported in the supplement. The tables
contain public-screen aggregate results; the drug-dose PIPs summarize
pseudobulk conditions, not individual cells.

`plot_descriptive.R` recomputes the descriptive tables from saved fits.
`score_mappings.py` recomputes annotation metrics and bootstrap summaries.
No historical figure file is required for rendering.
