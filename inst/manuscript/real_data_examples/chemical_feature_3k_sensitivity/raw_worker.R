#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: raw_worker.R <task-id> <processed-data-rds> <output-dir>")
}

task_id <- as.integer(args[[1L]])
data_path <- normalizePath(args[[2L]], mustWork = TRUE)
output_dir <- args[[3L]]
max_iter <- as.integer(Sys.getenv("CHEM_3K_MAX_ITER", "1000"))
if (is.na(max_iter) || max_iter < 1L) {
  stop("CHEM_3K_MAX_ITER must be a positive integer.")
}

suppressPackageStartupMessages({
  library(susieR)
  library(susieLMM)
})

required_versions <- c(susieR = "0.16.6", susieLMM = "0.0.18")
observed_versions <- vapply(names(required_versions), function(package) {
  as.character(utils::packageVersion(package))
}, character(1L))
if (!identical(unname(observed_versions), unname(required_versions))) {
  stop("Required susieR/susieLMM versions are ",
       paste(required_versions, collapse = "/"), "; observed ",
       paste(observed_versions, collapse = "/"), ".")
}

dat <- readRDS(data_path)
if (is.na(task_id) || task_id < 1L || task_id > ncol(dat$Y)) {
  stop("task-id must be between 1 and ", ncol(dat$Y), ".")
}
if (nrow(dat$X) != 3000L || nrow(dat$Y) != 3000L ||
    !identical(rownames(dat$X), rownames(dat$Y)) ||
    !identical(rownames(dat$X), rownames(dat$Sigma))) {
  stop("The selected-gene X, Y, and Sigma inputs are invalid.")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, sprintf("fit_%04d.rds", task_id))
allow_overwrite <- tolower(Sys.getenv(
  "CHEM_3K_ALLOW_OVERWRITE", "false"
)) %in% c("1", "true", "yes")
if (file.exists(output_path) && !allow_overwrite) {
  existing <- readRDS(output_path)
  if (identical(existing$task_id, task_id) &&
      identical(existing$response_name, colnames(dat$Y)[task_id])) {
    message("Validated existing result; leaving it unchanged: ", output_path)
    quit(save = "no", status = 0L)
  }
  stop("An incompatible result already exists: ", output_path)
}

X <- dat$X
y <- dat$Y[, task_id]
Sigma <- dat$Sigma
response_name <- colnames(dat$Y)[task_id]
gene_names <- colnames(X)

capture_fit <- function(code) {
  warnings <- character()
  started <- proc.time()[["elapsed"]]
  value <- withCallingHandlers(
    code,
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  list(
    value = value,
    warnings = unique(warnings),
    elapsed_seconds = proc.time()[["elapsed"]] - started
  )
}

summarize_model <- function(model) {
  cs <- model$sets$cs
  if (is.null(cs)) cs <- list()
  list(
    cs_genes = lapply(cs, function(indices) sort(gene_names[indices])),
    n_cs = length(cs),
    converged = isTRUE(model$converged),
    n_iter = model$niter,
    final_elbo = if (length(model$elbo)) utils::tail(model$elbo, 1L) else NA_real_
  )
}

message("Running ordinary SuSiE for ", response_name)
susie_run <- capture_fit(susieR::susie(
  X, y, L = 20, max_iter = max_iter, verbose = FALSE
))

message("Running susieLMM for ", response_name)
lmm_run <- capture_fit(susieLMM::susieLMM(
  X = X,
  y = y,
  Sigma = Sigma,
  L = 20,
  final_max_iter = max_iter,
  diagnostics = FALSE,
  verbose = FALSE
))

result <- list(
  task_id = task_id,
  response_name = response_name,
  preprocessing = paste(
    "full-object SCT; raw pseudobulk response; top-3,000 X/y genes",
    "ranked by DMSO SCT-residual variance"
  ),
  max_iter = max_iter,
  package_versions = observed_versions,
  susie = c(
    summarize_model(susie_run$value),
    list(
      warnings = susie_run$warnings,
      elapsed_seconds = susie_run$elapsed_seconds
    )
  ),
  susieLMM = c(
    summarize_model(lmm_run$value$model),
    list(
      sigma2 = lmm_run$value$sigma2,
      sigma_g2 = lmm_run$value$sigma_g2,
      warnings = lmm_run$warnings,
      elapsed_seconds = lmm_run$elapsed_seconds
    )
  )
)

temporary_path <- tempfile(
  pattern = sprintf("fit_%04d_", task_id),
  tmpdir = output_dir,
  fileext = ".rds.tmp"
)
saveRDS(result, temporary_path)
if (!file.rename(temporary_path, output_path)) {
  unlink(temporary_path)
  stop("Could not atomically install result: ", output_path)
}
message("Saved ", normalizePath(output_path))
