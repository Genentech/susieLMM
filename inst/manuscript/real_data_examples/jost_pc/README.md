# Figure 5: add PC-SuSiE to the covariance candidate

This separate analysis adds PC-SuSiE to both existing panels while retaining
exactly the saved SuSiE and covariance-susieLMM values. All generated results
remain in a new scratch directory. No manuscript figures or earlier results
are replaced. Submit with `JOST_PC_ROOT=/new/scratch/path bash submit.sh`.

Protocol chosen before inspecting PC-SuSiE outcomes:

- Same normalized profiles, 7,559 genes, 4,098 dictionary columns, 2,110 NTCs,
  14,025 positive cells, five NTC folds, and cell/chunk manifest as the
  covariance run `jost_covariance_20260928T205222Z_v2`.
- Learn 30 control PCs with centered, unscaled PCA via `prcomp_irlba`, fixed
  seed 1448145 + model number. For NTCs, learn PCs on the other four folds
  (1,688 training controls). For positive cells, learn PCs on all 2,110 NTCs.
  Training-control identities and PC loadings are saved for each model.
- Project only the response: `y_pc = y - U %*% crossprod(U, y)`.
  The dictionary is unchanged. The source Figure 5 uses normalized responses
  without subtracting a gene-wise NTC mean, so no additional control-mean
  subtraction is introduced. PCA itself is centered across training controls.
  This isolates the effect of response-only PC removal on the existing inputs.
  It is not the full RNA Fingerprinting preprocessing/classifier workflow.
- Match ordinary SuSiE in Figure 5: susieR 0.16.6, L=20, intercept=TRUE,
  standardize=TRUE, default prior and variance estimation. The existing
  susieLMM fit uses standardize=FALSE; that historical difference is retained.
  Initial max_iter=100, with a fresh max_iter=1000 fit only on nonconvergence.
  Save all warnings, retries, convergence flags, PIPs, sets, and target ranks.
- Preserve the original ranking tie rule (dictionary order), K=1:200, and
  reflected Gaussian density (bandwidth 0.02, 4,096 points). Label curves
  SuSiE, susieLMM, and PC-SuSiE; retain the random reference in panel B.
- No PC count tuning, normalization refitting, confidence threshold tuning,
  or significance claims.

Preparation verifies exact gene/cell alignment and the unchanged dictionary,
nonoverlapping training/test cells, orthonormal PCs, and zero residual
projection on the removed PCs. Model 1 also reproduces an original unmodified
SuSiE NTC fit before the fitting array is allowed to start. Aggregation checks
all 16,135 fits, matching cell identities, and complete convergence before
rendering. Nonconvergence stops figure creation and leaves diagnostics for review.

The launcher freezes scripts, baseline tables, manifests, and the susieR
package. Six preparations precede 1,618 fitting tasks (up to ten cells each),
followed by aggregation and the three-method candidate PDF/PNG. Arrays have
no concurrency cap. `submission.tsv` records job IDs as jobs are submitted.
