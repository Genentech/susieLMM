#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: compare_raw_preprocessing.R <restricted-sct-rds> <full-sct-rds> <output-dir>")
}

restricted_path <- normalizePath(args[[1]], mustWork = TRUE)
full_path <- normalizePath(args[[2]], mustWork = TRUE)
output_dir <- args[[3]]

restricted <- readRDS(restricted_path)
full <- readRDS(full_path)
for (component in c("X", "Y", "Sigma")) {
  if (!identical(dim(restricted[[component]]), dim(full[[component]])) ||
      !identical(dimnames(restricted[[component]]), dimnames(full[[component]]))) {
    stop(component, " dimensions or names differ between preprocessing inputs.")
  }
}

vector_correlation <- function(x, y) {
  n <- length(x)
  sx <- sum(x)
  sy <- sum(y)
  numerator <- sum(x * y) - sx * sy / n
  denominator <- sqrt(
    (sum(x * x) - sx * sx / n) *
      (sum(y * y) - sy * sy / n)
  )
  numerator / denominator
}

relative_rms <- function(old, new) {
  sqrt(sum((new - old)^2) / sum(old^2))
}

response_correlations <- vapply(seq_len(ncol(full$Y)), function(j) {
  stats::cor(restricted$Y[, j], full$Y[, j])
}, numeric(1))
response_relative_rms <- vapply(seq_len(ncol(full$Y)), function(j) {
  relative_rms(restricted$Y[, j], full$Y[, j])
}, numeric(1))

summary <- data.frame(
  component = c("X", "Y", "Sigma"),
  global_correlation = c(
    vector_correlation(restricted$X, full$X),
    vector_correlation(restricted$Y, full$Y),
    vector_correlation(restricted$Sigma, full$Sigma)
  ),
  relative_rms_difference = c(
    relative_rms(restricted$X, full$X),
    relative_rms(restricted$Y, full$Y),
    relative_rms(restricted$Sigma, full$Sigma)
  ),
  max_absolute_difference = c(
    max(abs(restricted$X - full$X)),
    max(abs(restricted$Y - full$Y)),
    max(abs(restricted$Sigma - full$Sigma))
  ),
  stringsAsFactors = FALSE
)

by_response <- data.frame(
  response_name = colnames(full$Y),
  correlation = response_correlations,
  relative_rms_difference = response_relative_rms,
  stringsAsFactors = FALSE
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(summary, file.path(output_dir, "preprocessing_matrix_comparison.csv"),
          row.names = FALSE)
write.csv(by_response, file.path(output_dir, "preprocessing_response_comparison.csv"),
          row.names = FALSE)

report <- c(
  "# Restricted-gene versus full-object SCT preprocessing",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  "",
  "```",
  capture.output(print(summary, row.names = FALSE)),
  "```",
  "",
  paste0("Median response correlation: ", signif(stats::median(response_correlations), 6)),
  paste0("Minimum response correlation: ", signif(min(response_correlations), 6)),
  paste0("Median response relative RMS difference: ",
         signif(stats::median(response_relative_rms), 6)),
  paste0("Maximum response relative RMS difference: ",
         signif(max(response_relative_rms), 6))
)
writeLines(report, file.path(output_dir, "PREPROCESSING_COMPARISON.md"))
print(summary, row.names = FALSE)
