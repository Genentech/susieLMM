#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==2L)
asset_dir <- normalizePath(args[1],mustWork=TRUE)
output_dir <- normalizePath(args[2],mustWork=TRUE)
chunk_manifest <- readRDS(file.path(asset_dir, "chunk_manifest.rds"))
manifest <- readRDS(file.path(asset_dir, "ntc_fold_manifest.rds"))
metadata <- readRDS(file.path(asset_dir, "crossfit_metadata.rds"))

records <- lapply(chunk_manifest$chunk_task, function(chunk_task) {
  path <- file.path(
    output_dir, sprintf("exploration_chunk_%04d.rds", chunk_task)
  )
  if (!file.exists(path)) {
    stop("Missing exploration chunk: ", path)
  }
  record <- readRDS(path)
  if (!identical(record$chunk_task, chunk_task) ||
      nrow(record$pip_susie) * 2L != nrow(record$metrics) ||
      !identical(dim(record$pip_susie), dim(record$pip_susieLMM))) {
    stop("Invalid exploration record for task ", chunk_task, ".")
  }
  record
})

metrics <- do.call(rbind, lapply(records, `[[`, "metrics"))
pip_susie <- do.call(rbind, lapply(records, `[[`, "pip_susie"))
pip_susieLMM <- do.call(rbind, lapply(records, `[[`, "pip_susieLMM"))
cell_order <- rownames(pip_susie)

if (nrow(pip_susie) != nrow(manifest) ||
    anyDuplicated(cell_order) ||
    !identical(cell_order, rownames(pip_susieLMM)) ||
    !setequal(cell_order, manifest$cell_name) ||
    any(!is.finite(pip_susie)) || any(!is.finite(pip_susieLMM))) {
  stop("Combined PIP matrices do not contain exactly one finite row per NTC.")
}
if (any(pip_susie < 0 | pip_susie > 1) ||
    any(pip_susieLMM < 0 | pip_susieLMM > 1)) {
  stop("At least one PIP lies outside [0, 1].")
}
if (nrow(metrics) != 2L * nrow(manifest) ||
    anyDuplicated(metrics[, c("cell_name", "method")])) {
  stop("Cell-level metrics are incomplete or duplicated.")
}

susie_metrics <- metrics[metrics$method == "SuSiE", , drop = FALSE]
lmm_metrics <- metrics[metrics$method == "susieLMM", , drop = FALSE]
susie_metrics <- susie_metrics[match(cell_order, susie_metrics$cell_name), ]
lmm_metrics <- lmm_metrics[match(cell_order, lmm_metrics$cell_name), ]
if (!identical(susie_metrics$cell_name, lmm_metrics$cell_name) ||
    !identical(susie_metrics$cell_name, cell_order)) {
  stop("Method-specific metrics do not align with the PIP matrices.")
}

pip_max_error <- max(
  abs(susie_metrics$max_pip - apply(pip_susie, 1L, max)),
  abs(lmm_metrics$max_pip - apply(pip_susieLMM, 1L, max)),
  abs(susie_metrics$sum_pip - rowSums(pip_susie)),
  abs(lmm_metrics$sum_pip - rowSums(pip_susieLMM))
)
if (pip_max_error > 1e-12) {
  stop("Stored PIP summaries do not match the full vectors.")
}

saveRDS(
  list(
    metrics = metrics,
    pip_susie = pip_susie,
    pip_susieLMM = pip_susieLMM,
    cell_order = cell_order
  ),
  file.path(output_dir, "exploration_combined.rds")
)
