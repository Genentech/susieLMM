#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: prepare_exploration.R <jost-data-rds> <asset-dir>")
}

data_path <- normalizePath(args[[1L]], mustWork = TRUE)
asset_dir <- normalizePath(args[[2L]], mustWork = TRUE)
output_path <- file.path(asset_dir, "selected_X.rds")
manifest <- readRDS(file.path(asset_dir, "ntc_fold_manifest.rds"))
fold_ids <- sort(unique(manifest$fold))
raw_response_paths <- file.path(
  asset_dir, sprintf("raw_Y_fold_%02d.rds", fold_ids)
)

if (file.exists(output_path) && all(file.exists(raw_response_paths))) {
  cat("All raw exploration assets already exist; leaving them unchanged.\n")
  quit(save = "no", status = 0L)
}

cat("Loading prepared Jost data from", data_path, "\n")
dat <- readRDS(data_path)
if (is.null(dat$X) || !is.matrix(dat$X) ||
    is.null(dat$Y_all) || !is.matrix(dat$Y_all)) {
  stop("Prepared Jost data does not contain matrix X and matrix Y_all.")
}

metadata <- readRDS(file.path(asset_dir, "crossfit_metadata.rds"))
expected_dim <- c(metadata$n_genes, metadata$n_fingerprints)
if (!identical(dim(dat$X), expected_dim) ||
    any(!is.finite(dat$X)) ||
    is.null(colnames(dat$X))) {
  stop("The raw design matrix does not match the cross-fit assets.")
}

if (!file.exists(output_path)) {
  temporary_path <- tempfile(
    pattern = "selected-X-", tmpdir = asset_dir, fileext = ".rds"
  )
  saveRDS(dat$X, temporary_path, compress = FALSE)
  if (!file.rename(temporary_path, output_path)) {
    stop("Failed to move the raw design asset to ", output_path)
  }
  cat("Saved", output_path, "with dimensions",
      paste(dim(dat$X), collapse = " x "), "\n")
} else {
  cat("Raw design asset already exists; leaving it unchanged:", output_path, "\n")
}

for (i in seq_along(fold_ids)) {
  fold_id <- fold_ids[[i]]
  fold_path <- raw_response_paths[[i]]
  if (file.exists(fold_path)) {
    cat("Raw response asset already exists; leaving it unchanged:", fold_path, "\n")
    next
  }
  held_out <- manifest$cell_index[manifest$fold == fold_id]
  fold_record <- list(
    fold = fold_id,
    cell_index = held_out,
    cell_name = as.character(colnames(dat$Y_all)[held_out]),
    Y_raw = as.matrix(dat$Y_all[, held_out, drop = FALSE])
  )
  if (!identical(fold_record$cell_name,
                 as.character(manifest$cell_name[manifest$fold == fold_id]))) {
    stop("Manifest and raw response names differ in fold ", fold_id, ".")
  }
  temporary_path <- tempfile(
    pattern = sprintf("raw-Y-fold-%02d-", fold_id),
    tmpdir = asset_dir, fileext = ".rds"
  )
  saveRDS(fold_record, temporary_path, compress = FALSE)
  if (!file.rename(temporary_path, fold_path)) {
    stop("Failed to move the raw response asset to ", fold_path)
  }
  cat("Saved", fold_path, "with", ncol(fold_record$Y_raw), "responses\n")
  rm(fold_record)
  invisible(gc())
}
