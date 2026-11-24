# Active three-panel Figure 6: covariance input (2026-09-28)

The user selected the saved covariance-based susieLMM analysis for Figure 6.
All three panels now use `lmm_mean_covariance`, not `lmm_mean`. The new
aggregates and source hash are in `covariance_figure/summary/`; the earlier
correlation aggregates remain in `summary/`. No regression was refitted.
The following caption describes the rebuilt figure. The manuscript prose
and embedded caption now describe the covariance analysis; the 2026-09-30
revision explicitly explains the drug-pair evaluation rationale.

**Covariance-based susieLMM returns fewer predicted drug-pair relationships
with higher observed precision and slightly lower recall than RNA
Fingerprinting.** Results cover 188 compounds at four doses. SuSiE and
susieLMM use the same responses after DMSO-mean correction; PC-SuSiE also
removes 30 control PCs, and RNA Fingerprinting uses its default pipeline.
susieLMM receives a shrinkage covariance estimate from DMSO controls,
normalized by its mean diagonal to retain relative gene variances.
**A:** Drug-pair precision and recall, pooling credible-set genes across
doses and using shared target annotations as the reference. These metrics
measure drug-pair annotation concordance, not direct-target identification.
The dashed line
shows the proportion of pairs sharing an annotated target (979/17,578,
5.6%). **B:** SuSiE–susieLMM outcomes at each dose, expressed as fractions
of all 188 compounds, with counts above bars. Conditions with no discovery
from either method are omitted. “Different credible sets” means both methods
return sets but their set collections differ. **C:** Number of drug-dose
conditions containing each of seven selected genes in a returned set,
counting each gene once per condition. Brackets describe changes relative
to SuSiE; all BAP1 and SUDS3 assignments involve HDAC-annotated compounds.
Panels B–C describe assignment patterns and do not establish their biological
accuracy. Annotation-negative pairs are not necessarily biologically false.

Precision/recall are 11.7/29.2% (SuSiE), 55.7/15.5% (susieLMM),
44.5/17.0% (PC-SuSiE), and 46.1/17.0% (RNA Fingerprinting).
Covariance susieLMM predicts 273 pairs, 152 annotation-positive; RNA
Fingerprinting predicts 360 pairs, 166 annotation-positive. Thus susieLMM
has 24.2% fewer predicted pairs and 8.4% fewer annotation-positive predictions.
These are net counts, not a claim that one method's predictions contain
the other's. No bootstrap intervals or ranking metrics are shown.

# Historical caption for Figure6_revision_recommended

Adopted 2026-09-12 as `Figure6.pdf`. The authoritative edited caption and
results are now in `main.tex`; `supp.tex` retains the updated dose-disagreement
and gene-recurrence stories in `FigureS_chemical_descriptive`, updates the
five-drug PIP illustration, and documents covariance as sensitivity. The
draft text below records development of both candidates before adoption.

**Background handling changes pharmacological annotation agreement in the
sci-Plex chemical screen.** The comparison includes ordinary SuSiE,
susieLMM, SuSiE after control-PC correction, and the released RNA
Fingerprinting pipeline. Ordinary SuSiE and susieLMM use the same
DMSO-mean-centered responses and unscaled genetic reference dictionary;
PC-SuSiE additionally removes 30 DMSO control PCs from the response.
The correlation-based susieLMM uses the control-estimated shrinkage correlation
matrix. Public regression fits use L=20; RNA Fingerprinting retains its
released screening, fitting, uncertainty propagation, and filtering workflow.

**A**, Precision and recall for unique compound pairs with at least one
shared credible-set gene, pooling each compound's discoveries across four
doses. Labels give compound coverage and average precision (AP). A pair is
annotation-positive when its compounds share at least one annotated target
label. The dashed line gives the annotation-positive prevalence
(979 of 17,578 pairs). **B**, Precision-recall curves obtained by ranking
compound pairs by Jaccard overlap of their discovered genes. The plot shows
the positive-score portion of the ranking; AP includes the tied zero scores.
**C**, AP calculated separately at each dose using the same 188-compound
universe. **D**, Differences in pooled AP between mean-centered susieLMM
and each comparator, with pointwise 95% intervals from 1,000 paired compound
bootstrap resamples. These metrics quantify agreement with incomplete
pharmacological annotations, rather than validated drug-gene mechanisms or
a biological false-discovery rate.

## Suggested text for the correlation-based analysis

With matched DMSO-mean-centered responses and unscaled reference fingerprints,
susieLMM increased pooled target-pair average precision from 8.2% for ordinary
SuSiE to 14.0% (paired compound bootstrap difference 5.8 percentage points,
95% interval 1.4--12.4). RNA Fingerprinting and PC-corrected SuSiE achieved
AP values of 14.8% and 16.0%, respectively, with no resolved AP advantage for
susieLMM over either comparator. susieLMM nevertheless returned mappings for
102 compounds, compared with 65 for RNA Fingerprinting and 82 for PC-SuSiE.
The results therefore support improved pooled annotation retrieval over
ordinary regression and a distinct coverage-selectivity tradeoff relative
to the more selective mapping approaches. Equal compound weighting changes
the ranking, emphasizing that this advantage depends on the retrieval objective.

This caption and paragraph refer to the correlation-based candidate. The
separate covariance-input exploration must be described explicitly if adopted.
The current manuscript has not been rewritten to adopt this candidate.

# Final extended candidate: Figure6_revision_covariance_comparison

Use the same A-C description above, with both susieLMM covariance inputs
shown. The correlation version uses `corpcor::cor.shrink`; the covariance
version uses `corpcor::cov.shrink`, retaining gene-wise control variances and
normalizing the mean diagonal to one. This scalar normalization changes
variance-component units only. All other LMM settings are held fixed.
Panel D shows covariance-LMM minus each of four comparators, with 95%
simultaneous intervals from the maximum absolute centered error across
1,000 paired compound bootstrap resamples. The covariance extension was
exploratory, motivated by control variance heterogeneity after the first
comparison, and has not been adopted in the manuscript automatically.

Suggested additional result: "Using the full control covariance increased
target-pair precision to 55.7%, compared with 46.1% for RNA Fingerprinting,
while both achieved approximately 14.8% pooled average precision. This
more selective covariance-based fit mapped 59 compounds, compared with
65 for RNA Fingerprinting and 102 for the correlation-based LMM. Bootstrap
intervals did not establish superiority over RNA Fingerprinting. These
results show that the covariance input changes the precision-coverage
tradeoff rather than placing susieLMM at a fixed intermediate operating point."
