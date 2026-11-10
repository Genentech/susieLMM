#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: validate_genes.R <chemical-data-rds> <output-dir>")
}

chemical_path <- normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- args[[2L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading the accepted full-SCT chemical input")
chemical <- readRDS(chemical_path)
if (!all(c("X", "Y", "Sigma", "Y_meta") %in% names(chemical))) {
  stop("Chemical input must contain X, Y, Sigma, and Y_meta.")
}
if (!identical(rownames(chemical$X), rownames(chemical$Sigma)) ||
    !identical(colnames(chemical$Sigma), rownames(chemical$X))) {
  stop("The accepted chemical X and Sigma gene orders do not match.")
}

eligible_genes <- intersect(rownames(chemical$X), rownames(chemical$Y))
validation <- data.frame(
  check = c(
    "x_genes", "y_genes", "eligible_intersection_genes",
    "chemical_responses", "fingerprints"
  ),
  value = c(
    nrow(chemical$X), nrow(chemical$Y), length(eligible_genes),
    ncol(chemical$Y), ncol(chemical$X)
  ),
  stringsAsFactors = FALSE
)
write.csv(validation, file.path(output_dir, "gene_validation.csv"), row.names = FALSE)
if (length(eligible_genes) < 3000L) {
  stop("The accepted chemical X/y intersection contains fewer than 3,000 genes.")
}

writeLines(
  c(
    "Accepted chemical X/y intersection is large enough for DMSO ranking.",
    paste0("Chemical source: ", chemical_path)
  ),
  file.path(output_dir, "preflight.ok")
)
message("Validated ", length(eligible_genes), " eligible X/y genes")
