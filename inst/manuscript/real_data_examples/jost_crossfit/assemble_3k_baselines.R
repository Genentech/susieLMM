#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L) {
  stop(paste(
    "Usage: assemble_3k_baselines.R <asset-dir> <crossfit-output-dir>",
    "<positive-output-dir> <baseline-dir>"
  ))
}

asset_dir <- normalizePath(args[[1L]], mustWork = TRUE)
crossfit_output_dir <- normalizePath(args[[2L]], mustWork = TRUE)
positive_output_dir <- normalizePath(args[[3L]], mustWork = TRUE)
baseline_dir <- args[[4L]]
dir.create(baseline_dir, recursive = TRUE, showWarnings = FALSE)

crossfit_manifest <- readRDS(file.path(asset_dir, "chunk_manifest.rds"))
crossfit_records <- lapply(crossfit_manifest$chunk_task, function(chunk_task) {
  path <- file.path(
    crossfit_output_dir, sprintf("result_chunk_%04d.rds", chunk_task)
  )
  if (!file.exists(path)) stop("Missing cross-fit result: ", path)
  record <- readRDS(path)
  if (!identical(record$chunk_task, chunk_task)) {
    stop("Cross-fit result has the wrong chunk identifier: ", path)
  }
  record
})
ntc <- do.call(rbind, lapply(crossfit_records, `[[`, "results"))
ntc <- ntc[order(ntc$cell_index), , drop = FALSE]
if (anyDuplicated(ntc$cell_index) ||
    any(!is.finite(ntc$max_pip_susie)) ||
    any(!is.finite(ntc$max_pip_susieLMM))) {
  stop("The 3,000-gene NTC results are incomplete or invalid.")
}
utils::write.csv(
  data.frame(max_pip_susie = ntc$max_pip_susie),
  file.path(baseline_dir, "ntc_susie_max_pips.csv"),
  row.names = FALSE
)

positive_manifest <- readRDS(
  file.path(asset_dir, "positive_chunk_manifest.rds")
)
positive_records <- lapply(positive_manifest$chunk_task, function(chunk_task) {
  path <- file.path(
    positive_output_dir,
    sprintf("positive_result_chunk_%04d.rds", chunk_task)
  )
  if (!file.exists(path)) stop("Missing positive-control result: ", path)
  record <- readRDS(path)
  if (!identical(record$chunk_task, chunk_task)) {
    stop("Positive-control result has the wrong chunk identifier: ", path)
  }
  record
})
positive <- do.call(rbind, lapply(positive_records, `[[`, "results"))
positive <- positive[order(positive$cell_index), , drop = FALSE]
if (anyDuplicated(positive$cell_index) ||
    any(!is.finite(positive$rank_susie)) ||
    any(!is.finite(positive$rank_susieLMM))) {
  stop("The 3,000-gene positive-control results are incomplete or invalid.")
}

top_k <- do.call(rbind, lapply(c("SuSiE", "susieLMM"), function(method) {
  ranks <- if (method == "SuSiE") positive$rank_susie else positive$rank_susieLMM
  data.frame(
    K = 1:200,
    Method = method,
    Accuracy = vapply(1:200, function(k) mean(ranks <= k), numeric(1L)),
    n = length(ranks),
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(
  top_k, file.path(baseline_dir, "top_k_accuracy.csv"), row.names = FALSE
)
utils::write.csv(
  positive[, c(
    "cell_index", "cell_name", "true_gene", "outer_iterations",
    "outer_converged", "susie_converged", "standard_susie_converged"
  )],
  file.path(baseline_dir, "positive_fit_diagnostics.csv"),
  row.names = FALSE
)

cat("Assembled", nrow(ntc), "NTC cells and", nrow(positive),
    "positive-control cells\n")
