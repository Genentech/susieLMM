# Chemical-screen 3,000-gene sensitivity analysis

This workflow reruns the Section 3.5 chemical analysis after first intersecting
the genes available in the Replogle fingerprint matrix and sci-Plex response.
Within that eligible universe, genes are ranked by their variance across DMSO
cell-level SCTransform Pearson residuals, and the top 3,000 are retained. Drug-
treated cells do not contribute to feature selection.

The analysis preserves the accepted 7,720-gene results. Large inputs and fit
records are written to
`/cv/scratch/u/chub9/susielmm/chemical_feature_3k_dmso_sensitivity`;
sensitivity figures use new filenames containing
`feature3k_dmso_sensitivity`.

The three rerun methods are:

- ordinary SuSiE on uncorrected drug-dose pseudobulk responses (`L = 20`);
- susieLMM on the same responses (`L = 20`), with the 3,000 by 3,000
  shrinkage correlation matrix estimated from vehicle cells only;
- the released/default RNA Fingerprinting pipeline, including vehicle-PC
  correction, its top-100 fingerprint screen, `L = 10`, fingerprint
  uncertainty propagation, and downstream credible-set filters.

SCTransform is applied to the complete public sci-Plex object before the
eligible intersection and DMSO-variance ranking, matching the accepted Section
3.5 normalization. The expensive SCTransform pass is shared by feature
selection, covariance preparation, and the RNA Fingerprinting run.

Submit the dependency chain with:

```sh
sh inst/manuscript/real_data_examples/chemical_feature_3k_sensitivity/submit.sh
```

The preflight requires at least 3,000 genes in the accepted `X`/`y`
intersection. The preparation job records the full DMSO-variance ranking and
the selected 3,000 genes. Final outputs include a full three-method sensitivity
figure, standalone panels, fit diagnostics, mapping tables, and a direct
7,720-gene-versus-3,000-gene comparison report.
