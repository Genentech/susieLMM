#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: validate_raw_fits.R <processed-data-rds> <result-dir> <diagnostic-csv>")
}

data_path <- normalizePath(args[[1L]], mustWork = TRUE)
result_dir <- normalizePath(args[[2L]], mustWork = TRUE)
diagnostic_path <- args[[3L]]
dat <- readRDS(data_path)
n_tasks <- ncol(dat$Y)
paths <- file.path(result_dir, sprintf("fit_%04d.rds", seq_len(n_tasks)))
missing <- paths[!file.exists(paths)]
if (length(missing)) {
  stop("Missing ", length(missing), " raw-method results; first: ", missing[[1L]])
}
records <- lapply(paths, readRDS)
diagnostics <- do.call(rbind, lapply(records, function(record) {
  data.frame(
    task_id = record$task_id,
    response_name = record$response_name,
    susie_converged = isTRUE(record$susie$converged),
    susie_n_iter = record$susie$n_iter,
    susie_warnings = paste(record$susie$warnings, collapse = " | "),
    susieLMM_converged = isTRUE(record$susieLMM$converged),
    susieLMM_n_iter = record$susieLMM$n_iter,
    susieLMM_warnings = paste(record$susieLMM$warnings, collapse = " | "),
    stringsAsFactors = FALSE
  )
}))
if (!identical(diagnostics$task_id, seq_len(n_tasks)) ||
    !identical(diagnostics$response_name, colnames(dat$Y))) {
  stop("Raw-method results are incomplete or out of order.")
}
dir.create(dirname(diagnostic_path), recursive = TRUE, showWarnings = FALSE)
write.csv(diagnostics, diagnostic_path, row.names = FALSE)
if (!all(diagnostics$susie_converged) ||
    !all(diagnostics$susieLMM_converged)) {
  stop(
    "Nonconverged fits remain: SuSiE=",
    sum(!diagnostics$susie_converged), ", susieLMM=",
    sum(!diagnostics$susieLMM_converged)
  )
}
message(
  "Validated ", n_tasks, " paired fits; warning-bearing fits: SuSiE=",
  sum(nzchar(diagnostics$susie_warnings)), ", susieLMM=",
  sum(nzchar(diagnostics$susieLMM_warnings))
)
