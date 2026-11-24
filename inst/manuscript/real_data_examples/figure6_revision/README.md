# Figure 6 and chemical supplementary results

The primary comparison uses DMSO-mean-centered pseudobulk responses with
ordinary SuSiE and covariance-based susieLMM, PC-corrected responses with
PC-SuSiE, and the released RNA Fingerprinting pipeline. All three regression
fits use the same unscaled dictionary, `L=20`, and `standardize=FALSE`.
The versions are susieR 0.16.6 and susieLMM 0.0.18.

## Replot from aggregate inputs

Run `sbatch adopt_figure_job.sh` to render the adopted three-panel Figure 6.
The job first rebuilds all three panels' aggregates from the saved covariance
mapping table, checks precision/recall against the saved results, and audits
the gene counts and HDAC annotations. It writes `covariance_figure/summary/`
and renders `Figure6.pdf` and `Figure6.png`; the previous figures are archived
under the scratch result directory. `FIGURE6_SOURCE_SUMMARY` overrides the
source directory; `FIGURE6_RESULT_ROOT` overrides the aggregate output root.
To render directly from the new repository aggregate snapshot in a Slurm
allocation, use `Rscript plot_three_panel.R covariance_figure ../../figures`.

The correlation-based aggregates in `summary/` and five-drug supplementary
figure are retained. `plot_five_drugs.R` renders that earlier analysis
separately. `FIGURE6_CAPTION.md` supplies the covariance figure caption;
`main.tex` and `supp.tex` describe the adopted covariance comparison.
The current plotting aggregates are also frozen in `../../render/inputs/figure6/`.

## Reproduce the analyses

The input preprocessing and released pipeline are in
`../chemical_pc_comparison/`. Complete those steps first. Then `submit.sh`
prepares mean-centered and PC-corrected queries, fits the three regression
methods across 752 drug-dose conditions, aggregates their credible sets with
the released pipeline output, and regenerates the main and supplementary
figures. Existing completed fits in `results/` and `pilot/` remain readable.
`FIG6_OFFICIAL_RESULT` can override the released pipeline result path.

`helpers.R` caches the response-independent covariance eigendecomposition
and design rotation; it preserves the installed fitting algorithm. The
worker retains only the three regression arms reported in the primary
comparison. `score_mappings.py` and `retrieval_metrics.py` implement the
annotation metrics, equal-compound summaries, and paired compound bootstrap
reported in the supplement. `plot_descriptive.R` produces the dose counts,
recurrent-gene counts, and five-drug PIP table from the saved fits.

After the primary aggregation completes, `submit_covariance.sh` reproduces
the covariance-input sensitivity reported in the supplement: 752 additional
susieLMM fits using normalized `corpcor::cov.shrink` input. It verifies the
saved fits, aggregates the results, and applies the same annotation metrics.
The removed semi-synthetic validation and unused comparison figures are not
part of this workflow.

All full analyses run under Slurm, account/QoS `fdfm_caris_ben`. Default saved
inputs and outputs are under
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911`. The launchers retain
the existing external input and package-library paths, including directories
named after earlier runs. Those paths do not require tracking the historical
analyses. No raw inputs, individual-cell records, or fitted objects belong in Git.

## Panel C grouping and BCR review (2026-09-12)

Panel subtitles are omitted. The first five genes (TRA2B, POLRMT, TSEN2,
ATRIP, MRPS14) are bracketed as "Broad recurrence reduced"; BAP1 and SUDS3
are bracketed as "HDAC-associated mappings retained," relative to SuSiE.
These are descriptive labels, not validated false/true-positive classes.
All BAP1 and SUDS3 assignments under all four methods involve an HDAC target
annotation. This is recorded in `summary/descriptive_recurrent_genes.csv`
as `n_hdac_conditions` and reproduced by `plot_descriptive.R`.

BCR remains in the aggregate record and the five-drug supplement. The
[original RNA Fingerprinting paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12458102/)
uses BCR fingerprints for dasatinib, bosutinib, and nilotinib in K562.
However, the pooled BCR counts also include other compounds; for example,
the 15 susieLMM conditions include Glesatinib and Trametinib. BCR is not an
HDAC-associated example and its total recurrence should not be labeled
uniformly correct. The prior Nilotinib high-dose loss claim does not hold
in these mean-centered fits: PIP remains near one for both methods.

The counts were audited against the saved public-screen mappings under
`/cv/scratch/u/chub9/susielmm/figure6_revision_20260911/biological_audit/`
(jobs 21409441 and 21409485). No regressions were refitted. The reference
screenshot predates the accepted mean-centered fits; its older bar heights
were not reused.
