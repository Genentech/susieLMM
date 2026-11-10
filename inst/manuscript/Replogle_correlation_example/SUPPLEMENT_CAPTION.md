**Gene co-expression networks and held-out reproducibility in Replogle K562
non-targeting controls.** **(A)** Six networks contain the same 48 frozen core
genes as the main heatmap. Within-core edges are drawn when absolute discovery
Pearson correlation is at least 0.10; color and width show held-out Pearson
correlation and its magnitude. Colors saturate beyond ±0.6. Filled nodes
support the qualitative annotation; white nodes are other members of mixed
cores. Circular positions have no spatial or regulatory meaning. Titles
average all 28 within-core pairs. This display threshold differs from the
reciprocal-top-10 positive network used for community discovery. Only
within-core edges are shown; missing edges do not imply independence.
**(B)** All 15 eligible discovered communities (at least five genes), each
represented by its frozen core of up to eight genes. After QC, whole Run_ID
groups were shuffled within three plates and assigned alternately to discovery
(135 runs, 31,886 cells) and validation (134 runs, 31,664 cells), using seed
20261022. Cells from both batches sharing a Run_ID remained in the same split.
The expressed-gene universe, network, communities and core genes were selected
using discovery data. Normalization was fitted separately in each split,
adjusting library size, batch and plate and centering within batch/run; panel
B uses no additional cell-cycle adjustment. Within each validation run, Pearson
correlations across cells were averaged over all distinct gene pairs in each
fixed core. Points average these 134 run-level summaries equally; bars are
95% percentile intervals from 2,000 bootstrap resamples of runs. Text counts
runs with positive mean correlation, not significant tests. Rows are ordered
by discovery mean correlation. The original S-phase/G2M reference cores in A
are distinct from the network-discovered reference communities in B. This
single fixed split assesses persistence of selected co-expression patterns,
not model recovery or false-discovery control. Runs share an experiment and
validation normalization and are not independent biological cohorts; intervals
are conditional descriptive summaries. Annotation/prioritization is exploratory,
and the validation split has been inspected in prior exploratory analyses.
