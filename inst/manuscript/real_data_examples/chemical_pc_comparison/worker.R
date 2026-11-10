#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: worker.R <task-id> <processed-data-rds> <pc-data-rds> <output-dir>")
}

task_id <- as.integer(args[[1]])
processed_path <- normalizePath(args[[2]], mustWork = TRUE)
pc_path <- normalizePath(args[[3]], mustWork = TRUE)
output_dir <- args[[4]]
max_iter <- as.integer(Sys.getenv("CHEM_PC_MAX_ITER", "100"))
if (is.na(max_iter) || max_iter < 1L) {
  stop("CHEM_PC_MAX_ITER must be a positive integer.")
}

suppressPackageStartupMessages(library(susieR))
observed_version <- as.character(utils::packageVersion("susieR"))
if (observed_version != "0.16.6") {
  stop("This analysis requires susieR 0.16.6; observed ", observed_version, ".")
}

current <- readRDS(processed_path)
pc <- readRDS(pc_path)
if (!identical(rownames(current$X), rownames(pc$Y_pc))) {
  stop("X and PC-corrected Y gene orders do not match.")
}
if (!identical(colnames(current$Y), colnames(pc$Y_pc))) {
  stop("Raw and PC-corrected response columns do not match.")
}
if (is.na(task_id) || task_id < 1L || task_id > ncol(pc$Y_pc)) {
  stop("task-id must be between 1 and ", ncol(pc$Y_pc), ".")
}

X <- current$X
y <- pc$Y_pc[, task_id]
response_name <- colnames(pc$Y_pc)[task_id]

warnings <- character()
started <- proc.time()[["elapsed"]]
fit <- withCallingHandlers(
  susieR::susie(X, y, L = 20, max_iter = max_iter, verbose = FALSE),
  warning = function(condition) {
    warnings <<- c(warnings, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }
)
elapsed_seconds <- proc.time()[["elapsed"]] - started

cs <- fit$sets$cs
if (is.null(cs)) {
  cs <- list()
}
gene_names <- colnames(X)
cs_genes <- lapply(cs, function(indices) sort(gene_names[indices]))

result <- list(
  task_id = task_id,
  response_name = response_name,
  method = "SuSiE (30-control-PC residual)",
  n_control_pcs = pc$validation$n_control_pcs,
  rna_fingerprinting_commit = pc$provenance$rna_fingerprinting_commit,
  processed_input_sha256 = pc$provenance$processed_input_sha256,
  package_version = observed_version,
  max_iter = max_iter,
  pip = stats::setNames(fit$pip, gene_names),
  cs_genes = cs_genes,
  n_cs = length(cs_genes),
  converged = isTRUE(fit$converged),
  n_iter = fit$niter,
  final_elbo = if (length(fit$elbo)) utils::tail(fit$elbo, 1L) else NA_real_,
  warnings = unique(warnings),
  elapsed_seconds = elapsed_seconds
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, sprintf("fit_%04d.rds", task_id))
saveRDS(result, output_path)
message("Saved ", normalizePath(output_path))
