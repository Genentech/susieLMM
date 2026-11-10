#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(glmGamPoi)
  library(corpcor)
})
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

paths <- analysis_paths()
fold <- env_integer("SIGMA_FOLD", env_integer("SLURM_ARRAY_TASK_ID", 1L))
if (!fold %in% 1:2) stop("SIGMA_FOLD must be 1 or 2")
prepared <- readRDS(paths$prepared)
indices <- which(prepared$cell_data$crossfit_fold == fold)
counts <- prepared$counts[, indices, drop = FALSE]
cell_data <- prepared$cell_data[indices, , drop = FALSE]
size_factors <- prepared$size_factors[indices]

design <- full_rank_model_matrix(~ batch + plate, cell_data)
message("Fitting direct null model for fold ", fold, ": ", nrow(counts), " genes x ", ncol(counts), " cells")
fit <- glmGamPoi::glm_gp(
  counts,
  design = design,
  size_factors = size_factors,
  overdispersion = TRUE,
  overdispersion_shrinkage = TRUE,
  verbose = TRUE
)

linear_predictor <- fit$Beta %*% t(design)
linear_predictor <- sweep(linear_predictor, 2L, log(size_factors), "+")
fitted_mean <- exp(linear_predictor)
rm(linear_predictor)
dispersion <- as.numeric(fit$overdispersions)
variance <- fitted_mean + sweep(fitted_mean^2, 1L, dispersion, "*")
pearson <- (as.matrix(counts) - fitted_mean) / sqrt(variance)
rm(fitted_mean, variance)
rownames(pearson) <- rownames(counts)
pearson <- center_within_strata(pearson, cell_data$Run_ID)
if (any(!is.finite(pearson))) stop("Non-finite Pearson residuals")

message("Estimating shrinkage correlation from Pearson residuals")
sigma_cell <- corpcor::cor.shrink(t(pearson), verbose = TRUE)
dimnames(sigma_cell) <- list(rownames(counts), rownames(counts))
saveRDS(sigma_cell, file.path(paths$root, sprintf("Sigma_cell_fold%d.rds", fold)))
saveRDS(
  list(
    fold = fold,
    n_cells = ncol(counts),
    design_columns = colnames(design),
    mean_overdispersion = mean(fit$overdispersions),
    median_overdispersion = stats::median(fit$overdispersions)
  ),
  file.path(paths$root, sprintf("cell_fit_summary_fold%d.rds", fold))
)
message("Finished fold ", fold)
