#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dsassembly)
  library(SummarizedExperiment)
  library(Matrix)
})
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

binomial_deviance_chunked <- function(counts, totals, chunk_size = 100L) {
  if (any(!is.finite(totals) | totals <= 0)) stop("Cell totals must be finite and positive")
  gene_totals <- Matrix::rowSums(counts)
  grand_total <- sum(totals)
  probability <- gene_totals / grand_total
  if (any(probability <= 0 | probability >= 1)) stop("Invalid fitted binomial probabilities")
  saturated_total_term <- sum(totals * log(totals))
  deviance <- numeric(nrow(counts))
  starts <- seq.int(1L, nrow(counts), by = chunk_size)

  for (chunk_index in seq_along(starts)) {
    indices <- starts[chunk_index]:min(starts[chunk_index] + chunk_size - 1L, nrow(counts))
    observed <- as.matrix(counts[indices, , drop = FALSE])
    remaining <- matrix(totals, nrow = length(indices), ncol = length(totals), byrow = TRUE) - observed
    if (any(remaining < 0)) stop("A gene count exceeded its cell library total")

    positive <- observed > 0
    observed[positive] <- observed[positive] * log(observed[positive])
    observed[!positive] <- 0
    observed_term <- rowSums(observed)
    rm(observed, positive)

    positive <- remaining > 0
    remaining[positive] <- remaining[positive] * log(remaining[positive])
    remaining[!positive] <- 0
    remaining_term <- rowSums(remaining)
    rm(remaining, positive)

    successes <- gene_totals[indices]
    failures <- grand_total - successes
    fitted_term <- successes * log(probability[indices]) +
      failures * log1p(-probability[indices])
    deviance[indices] <- 2 * (observed_term + remaining_term - saturated_total_term - fitted_term)
    if (chunk_index %% 10L == 0L || chunk_index == length(starts)) {
      message("  binomial-deviance block ", chunk_index, "/", length(starts))
    }
  }
  pmax(deviance, 0)
}

paths <- analysis_paths()
dataset_id <- env_character("REPLOGLE_DATASET_ID", "DS000019892")
n_hvg <- env_integer("SIGMA_N_HVG", 3000L)
minimum_detection_fraction <- as.numeric(env_character("SIGMA_MIN_DETECTION", "0.01"))

message("Loading ", dataset_id)
mae <- dsassembly::getDataset(dataset_id)
sce <- mae[["K562_gwps"]]
cell_data <- as.data.frame(SummarizedExperiment::colData(sce))

required <- c("qc_pass", "doublet", "total_counts", "gene", "Run_ID", "batch")
missing <- setdiff(required, colnames(cell_data))
if (length(missing)) stop("Missing colData fields: ", paste(missing, collapse = ", "))

is_control <- as.character(cell_data$gene) %in% c("NTC_control", "non-targeting")
keep_cells <- is_control & as.logical(cell_data$qc_pass) & !as.logical(cell_data$doublet) &
  is.finite(cell_data$total_counts) & cell_data$total_counts > 0 & !is.na(cell_data$Run_ID)
if (!all(is_control)) warning(sum(!is_control), " non-control cells were excluded")
sce <- sce[, keep_cells]
cell_data <- cell_data[keep_cells, , drop = FALSE]

run_counts <- table(cell_data$Run_ID)
keep_runs <- names(run_counts)[run_counts >= 4L]
keep_cells <- as.character(cell_data$Run_ID) %in% keep_runs
sce <- sce[, keep_cells]
cell_data <- cell_data[keep_cells, , drop = FALSE]

cell_data$Run_ID <- factor(as.character(cell_data$Run_ID))
cell_data$batch <- factor(as.character(cell_data$batch))
cell_data$plate <- factor(sub("_[^_]+$", "", as.character(cell_data$Run_ID)))
cell_data$crossfit_fold <- assign_crossfit_folds(cell_data$Run_ID, seed = 20260908L)

size_factors <- as.numeric(cell_data$total_counts)
size_factors <- size_factors / mean(size_factors)
if (any(!is.finite(size_factors) | size_factors <= 0)) stop("Invalid library-size factors")

row_data_full <- as.data.frame(SummarizedExperiment::rowData(sce))
eligible <- rep(TRUE, nrow(sce))
if ("feature_types" %in% colnames(row_data_full)) {
  eligible <- eligible & as.character(row_data_full$feature_types) == "Gene Expression"
}
if ("mt" %in% colnames(row_data_full)) eligible <- eligible & !as.logical(row_data_full$mt)
if ("ribo" %in% colnames(row_data_full)) eligible <- eligible & !as.logical(row_data_full$ribo)
eligible[is.na(eligible)] <- FALSE

message("Realizing eligible raw counts as a sparse matrix")
counts <- methods::as(SummarizedExperiment::assay(sce, "counts", withDimnames = FALSE)[eligible, ],
                      "dgCMatrix")
rownames(counts) <- make.unique(rownames(sce)[eligible])
colnames(counts) <- colnames(sce)

detected <- Matrix::rowSums(counts > 0)
minimum_detected <- max(100L, ceiling(minimum_detection_fraction * ncol(counts)))
keep_genes <- detected >= minimum_detected
counts <- counts[keep_genes, , drop = FALSE]
detected <- detected[keep_genes]
message("Genes after detection/mitochondrial/ribosomal filters: ", nrow(counts))
if (nrow(counts) < n_hvg) stop("Only ", nrow(counts), " eligible genes for ", n_hvg, " requested HVGs")

rm(mae, sce, row_data_full)
gc()
message("Computing the exact binomial deviance in bounded-memory gene blocks")
deviance <- binomial_deviance_chunked(counts, as.numeric(cell_data$total_counts))

order_hvg <- order(deviance, decreasing = TRUE)[seq_len(n_hvg)]
counts <- counts[order_hvg, , drop = FALSE]
gene_data <- data.frame(
  gene = rownames(counts),
  binomial_deviance = deviance[order_hvg],
  n_cells_detected = detected[order_hvg],
  stringsAsFactors = FALSE,
  row.names = rownames(counts)
)

minimal_cell_data <- data.frame(
  cell_id = colnames(counts),
  Run_ID = cell_data$Run_ID,
  batch = cell_data$batch,
  plate = cell_data$plate,
  crossfit_fold = cell_data$crossfit_fold,
  total_counts = as.numeric(cell_data$total_counts),
  pct_counts_mt = as.numeric(cell_data$pct_counts_mt),
  pct_counts_ribo = as.numeric(cell_data$pct_counts_ribo),
  phase = as.character(cell_data$phase),
  stringsAsFactors = FALSE,
  row.names = colnames(counts)
)

prepared <- list(
  counts = counts,
  size_factors = size_factors,
  cell_data = minimal_cell_data,
  gene_data = gene_data,
  provenance = list(
    dataset_id = dataset_id,
    experiment = "K562_gwps",
    assay = "counts",
    controls = c("NTC_control", "non-targeting"),
    qc = "qc_pass == TRUE; doublet == FALSE; total_counts > 0; Run_ID has >=4 controls",
    size_factors = "total_counts divided by its mean (library-size factors computed before gene filtering)",
    features = paste0("top ", n_hvg, " binomial-deviance genes among non-mito/ribo genes detected in >=",
                      minimum_detected, " control cells"),
    crossfit_seed = 20260908L,
    direct_model = "glmGamPoi ~ batch + plate; Pearson residuals centered within Run_ID",
    pseudo_de_model = "glmGamPoi ~ batch + plate + pseudo_treatment; labels balanced within Run_ID"
  )
)

saveRDS(prepared, paths$prepared, compress = FALSE)
write.csv(gene_data, file.path(paths$root, "genes.csv"), row.names = FALSE)
write.csv(minimal_cell_data, file.path(paths$root, "cells.csv"), row.names = FALSE)
write.csv(
  data.frame(
    dataset_id = dataset_id,
    n_cells = ncol(counts),
    n_genes = nrow(counts),
    n_runs = nlevels(minimal_cell_data$Run_ID),
    n_plates = nlevels(minimal_cell_data$plate),
    fold1_cells = sum(minimal_cell_data$crossfit_fold == 1L),
    fold2_cells = sum(minimal_cell_data$crossfit_fold == 2L),
    min_cells_per_run = min(table(minimal_cell_data$Run_ID)),
    median_cells_per_run = stats::median(table(minimal_cell_data$Run_ID)),
    max_cells_per_run = max(table(minimal_cell_data$Run_ID))
  ),
  file.path(paths$root, "preparation_summary.csv"), row.names = FALSE
)
write_session_info(file.path(paths$root, "prepare_session_info.txt"))
message("Saved ", paths$prepared)
