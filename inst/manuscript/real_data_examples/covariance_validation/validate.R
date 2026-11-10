#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(RSpectra))
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

plain_matrix <- function(x) {
  class(x) <- c("matrix", "array")
  x
}

paths <- analysis_paths()
matrix_file <- function(name) file.path(paths$root, paste0(name, ".rds"))

sigma_cell <- plain_matrix(readRDS(matrix_file("Sigma_cell")))
sigma_de <- plain_matrix(readRDS(matrix_file("Sigma_DE")))
sigma_cell_1 <- readRDS(matrix_file("Sigma_cell_fold1"))
sigma_cell_2 <- readRDS(matrix_file("Sigma_cell_fold2"))
sigma_de_1 <- readRDS(matrix_file("Sigma_DE_fold1"))
sigma_de_2 <- readRDS(matrix_file("Sigma_DE_fold2"))

matrices <- list(
  Sigma_cell = sigma_cell,
  Sigma_DE = sigma_de,
  Sigma_cell_fold1 = sigma_cell_1,
  Sigma_cell_fold2 = sigma_cell_2,
  Sigma_DE_fold1 = sigma_de_1,
  Sigma_DE_fold2 = sigma_de_2
)

reference_names <- rownames(sigma_cell)
if (is.null(reference_names) || anyDuplicated(reference_names)) {
  stop("Final matrices require unique gene names")
}

integrity <- do.call(rbind, lapply(names(matrices), function(name) {
  x <- plain_matrix(matrices[[name]])
  if (!identical(dim(x), dim(sigma_cell))) stop(name, " has unexpected dimensions")
  if (!identical(rownames(x), reference_names) || !identical(colnames(x), reference_names)) {
    stop(name, " has unexpected gene names or order")
  }
  if (any(!is.finite(x))) stop(name, " contains non-finite entries")
  data.frame(
    matrix = name,
    n_genes = nrow(x),
    max_asymmetry = max(abs(x - t(x))),
    max_diagonal_error = max(abs(diag(x) - 1)),
    smallest_eigenvalue = RSpectra::eigs_sym(x, k = 1L, which = "SA")$values
  )
}))
write.csv(integrity, file.path(paths$root, "matrix_integrity.csv"), row.names = FALSE)

comparisons <- read.csv(file.path(paths$root, "matrix_comparisons.csv"), check.names = FALSE)
lookup <- function(label) comparisons$pearson_offdiag[comparisons$comparison == label]
r_cell_split <- lookup("Sigma_cell fold1 vs fold2")
r_de_split <- lookup("Sigma_DE fold1 vs fold2")
r_cross_12 <- lookup("cross-fit: Sigma_cell fold1 vs Sigma_DE fold2")
r_cross_21 <- lookup("cross-fit: Sigma_cell fold2 vs Sigma_DE fold1")
r_final <- lookup("Sigma_cell vs Sigma_DE")

single_fold_noise_ceiling <- sqrt(r_cell_split * r_de_split)
mean_crossfit_r <- mean(c(r_cross_12, r_cross_21))
cell_average_reliability <- 2 * r_cell_split / (1 + r_cell_split)
de_average_reliability <- 2 * r_de_split / (1 + r_de_split)
average_noise_ceiling <- sqrt(cell_average_reliability * de_average_reliability)

lambda <- vapply(
  list(sigma_cell_1, sigma_cell_2, sigma_de_1, sigma_de_2),
  function(x) as.numeric(attr(x, "lambda")),
  numeric(1)
)
names(lambda) <- c("cell_fold1", "cell_fold2", "de_fold1", "de_fold2")
if (any(!is.finite(lambda))) stop("Missing shrinkage intensity attribute")

unshrink <- function(x, lambda) {
  x <- plain_matrix(x)
  (x - lambda * diag(nrow(x))) / (1 - lambda)
}
raw_cell <- (unshrink(sigma_cell_1, lambda[["cell_fold1"]]) +
               unshrink(sigma_cell_2, lambda[["cell_fold2"]])) / 2
raw_de <- (unshrink(sigma_de_1, lambda[["de_fold1"]]) +
             unshrink(sigma_de_2, lambda[["de_fold2"]])) / 2

k <- 50L
eig_raw_cell <- RSpectra::eigs_sym(raw_cell, k = k, which = "LA")
eig_raw_de <- RSpectra::eigs_sym(raw_de, k = k, which = "LA")

validation <- data.frame(
  metric = c(
    "cell_fold_offdiag_reliability",
    "de_fold_offdiag_reliability",
    "single_fold_cross_method_noise_ceiling",
    "mean_independent_crossfit_offdiag_correlation",
    "crossfit_fraction_of_noise_ceiling",
    "final_offdiag_correlation",
    "cell_average_spearman_brown_reliability",
    "de_average_spearman_brown_reliability",
    "final_average_noise_ceiling",
    "final_fraction_of_noise_ceiling",
    "cell_fold1_shrinkage_lambda",
    "cell_fold2_shrinkage_lambda",
    "de_fold1_shrinkage_lambda",
    "de_fold2_shrinkage_lambda",
    "unshrunk_top_eigenvalue_cell",
    "unshrunk_top_eigenvalue_de",
    "unshrunk_top_eigenvalue_ratio_de_to_cell",
    "unshrunk_top50_eigenvalue_correlation"
  ),
  value = c(
    r_cell_split,
    r_de_split,
    single_fold_noise_ceiling,
    mean_crossfit_r,
    mean_crossfit_r / single_fold_noise_ceiling,
    r_final,
    cell_average_reliability,
    de_average_reliability,
    average_noise_ceiling,
    r_final / average_noise_ceiling,
    lambda,
    eig_raw_cell$values[1],
    eig_raw_de$values[1],
    eig_raw_de$values[1] / eig_raw_cell$values[1],
    stats::cor(eig_raw_cell$values, eig_raw_de$values)
  )
)
write.csv(validation, file.path(paths$root, "validation_summary.csv"), row.names = FALSE)
message("Validated final covariance matrices under ", paths$root)
