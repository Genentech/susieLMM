#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) {
  stop(paste(
    "Usage: prepare_and_rnaf.R <library-dir> <sciplex-rds>",
    "<accepted-full-sct-rds> <rna-fingerprinting-source-dir>",
    "<rna-fingerprinting-data-source-dir>",
    "<processed-output-rds> <official-output-rds>"
  ))
}

library_dir <- normalizePath(args[[1L]], mustWork = TRUE)
sciplex_path <- normalizePath(args[[2L]], mustWork = TRUE)
accepted_path <- normalizePath(args[[3L]], mustWork = TRUE)
rnaf_source <- normalizePath(args[[4L]], mustWork = TRUE)
rnaf_data_source <- normalizePath(args[[5L]], mustWork = TRUE)
processed_output <- args[[6L]]
official_output <- args[[7L]]
.libPaths(c(library_dir, .libPaths()))

suppressPackageStartupMessages({
  library(RNAFingerprinting)
  library(RNAFingerprintingData)
  library(Seurat)
  library(SingleCellExperiment)
  library(Matrix)
  library(corpcor)
})

expected_rnaf_commit <- "4004c8d04c41cdccff22b982411121cc574d5ed1"
expected_data_commit <- "92ac7f5a8dcf35cc4a4d44a14115eb3e78ab429b"

git_commit <- function(path) {
  trimws(system2("git", c("-C", shQuote(path), "rev-parse", "HEAD"),
                 stdout = TRUE)[[1L]])
}
sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1L]], "[[:space:]]+")[[1L]][[1L]]
}

observed_rnaf_commit <- git_commit(rnaf_source)
observed_data_commit <- git_commit(rnaf_data_source)
if (observed_rnaf_commit != expected_rnaf_commit ||
    observed_data_commit != expected_data_commit) {
  stop("RNA Fingerprinting source or data commit does not match the accepted run.")
}

message("Reading accepted full-object-SCT chemical analysis data")
accepted <- readRDS(accepted_path)
if (!all(c("X", "Y", "Y_meta") %in% names(accepted))) {
  stop("Accepted input must contain X, Y, and Y_meta.")
}
eligible_genes <- intersect(rownames(accepted$X), rownames(accepted$Y))
if (length(eligible_genes) < 3000L) {
  stop("Accepted X/y intersection contains fewer than 3,000 genes.")
}
eligible_X <- accepted$X[eligible_genes, , drop = FALSE]
eligible_Y <- accepted$Y[eligible_genes, , drop = FALSE]
Y_meta <- accepted$Y_meta
expected_responses <- colnames(eligible_Y)
rm(accepted)
invisible(gc())

message("Reading the complete public sci-Plex K562 24-hour object")
sci_cds <- readRDS(sciplex_path)
counts_mat <- SummarizedExperiment::assay(sci_cds, "counts")
gene_meta <- as.data.frame(SummarizedExperiment::rowData(sci_cds))
if (!"gene_short_name" %in% names(gene_meta)) {
  stop("The public sci-Plex object has no gene_short_name row metadata.")
}
gene_symbols <- as.character(gene_meta$gene_short_name)
valid_genes <- !is.na(gene_symbols) & nzchar(gene_symbols) &
  !duplicated(gene_symbols)
counts_mat <- counts_mat[valid_genes, , drop = FALSE]
rownames(counts_mat) <- gene_symbols[valid_genes]

meta_data <- as.data.frame(SummarizedExperiment::colData(sci_cds))
if (!all(c("product_name", "dose") %in% names(meta_data))) {
  stop("The sci-Plex metadata must contain product_name and dose.")
}
meta_data$fingerprint_condition <- ifelse(
  meta_data$product_name == "Vehicle",
  "Vehicle",
  paste(meta_data$product_name, meta_data$dose, sep = "_")
)
rm(sci_cds, gene_meta, gene_symbols, valid_genes)
invisible(gc())

eligible_genes <- eligible_genes[eligible_genes %in% rownames(counts_mat)]
if (length(eligible_genes) < 3000L) {
  stop("Fewer than 3,000 accepted X/y genes are present in sci-Plex counts.")
}
eligible_X <- eligible_X[eligible_genes, , drop = FALSE]
eligible_Y <- eligible_Y[eligible_genes, , drop = FALSE]
treated_labels <- unique(meta_data$fingerprint_condition[
  meta_data$product_name != "Vehicle"
])
if (length(treated_labels) != 752L ||
    !setequal(treated_labels, expected_responses)) {
  stop("The 752 sci-Plex treatment labels do not match the accepted input.")
}

message("Running SCTransform on the complete public sci-Plex object")
options(future.globals.maxSize = 100 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) {
  future::plan("sequential")
}
set.seed(1448145)
sci_seurat <- SeuratObject::CreateSeuratObject(
  counts = counts_mat,
  meta.data = meta_data
)
rm(counts_mat, meta_data)
invisible(gc())
sci_seurat <- Seurat::SCTransform(
  sci_seurat,
  return.only.var.genes = FALSE,
  seed.use = 1448145,
  verbose = TRUE
)

sct_data <- SeuratObject::GetAssayData(
  sci_seurat,
  assay = "SCT",
  layer = "scale.data"
)
cell_meta <- sci_seurat@meta.data[, c(
  "product_name", "fingerprint_condition"
), drop = FALSE]
n_sct_features <- nrow(sct_data)
n_cells <- ncol(sci_seurat)
treated <- which(cell_meta$product_name != "Vehicle")
vehicle <- which(cell_meta$product_name == "Vehicle")

eligible_genes <- eligible_genes[eligible_genes %in% rownames(sct_data)]
if (length(eligible_genes) < 3000L) {
  stop("Fewer than 3,000 eligible genes are present in the SCT assay.")
}
message("Ranking eligible X/y genes by variance across DMSO SCT residuals")
dmso_data <- as.matrix(sct_data[eligible_genes, vehicle, drop = FALSE])
dmso_sum <- rowSums(dmso_data)
dmso_sum_sq <- rowSums(dmso_data * dmso_data)
dmso_variance <- pmax(
  (dmso_sum_sq - dmso_sum^2 / ncol(dmso_data)) / (ncol(dmso_data) - 1L),
  0
)
gene_order <- order(-dmso_variance, eligible_genes, method = "radix")
gene_ranking <- data.frame(
  gene = eligible_genes[gene_order],
  dmso_sct_variance = dmso_variance[gene_order],
  rank = seq_along(gene_order),
  selected = seq_along(gene_order) <= 3000L,
  stringsAsFactors = FALSE
)
selected_table <- gene_ranking[gene_ranking$selected, , drop = FALSE]
selected_genes <- selected_table$gene
if (length(selected_genes) != 3000L || anyDuplicated(selected_genes)) {
  stop("DMSO variance ranking did not produce exactly 3,000 unique genes.")
}
dir.create(dirname(processed_output), recursive = TRUE, showWarnings = FALSE)
write.csv(gene_ranking,
          file.path(dirname(processed_output), "dmso_gene_ranking.csv"),
          row.names = FALSE)
write.csv(selected_table,
          file.path(dirname(processed_output), "selected_genes_3k.csv"),
          row.names = FALSE)

X <- eligible_X[selected_genes, , drop = FALSE]
accepted_Y <- eligible_Y[selected_genes, , drop = FALSE]
Y_cells <- as.matrix(sct_data[selected_genes, , drop = FALSE])
rm(sct_data, dmso_data, dmso_sum, dmso_sum_sq, dmso_variance,
   gene_order, eligible_X, eligible_Y)
invisible(gc())

if (!identical(colnames(Y_cells), rownames(cell_meta))) {
  stop("Selected SCT columns and cell metadata are not aligned.")
}
group_index <- match(
  cell_meta$fingerprint_condition[treated], expected_responses
)
if (anyNA(group_index)) {
  stop("At least one treated cell could not be assigned to a response.")
}
group_matrix <- Matrix::sparseMatrix(
  i = treated,
  j = group_index,
  x = 1,
  dims = c(ncol(Y_cells), length(expected_responses)),
  dimnames = list(colnames(Y_cells), expected_responses)
)
reconstructed_Y <- as.matrix(Y_cells %*% group_matrix)
rownames(reconstructed_Y) <- selected_genes
if (!identical(colnames(reconstructed_Y), expected_responses)) {
  stop("Reconstructed pseudobulk responses are out of order.")
}

response_difference <- reconstructed_Y - accepted_Y
response_validation <- c(
  max_abs_difference = max(abs(response_difference)),
  root_mean_square_difference = sqrt(mean(response_difference^2)),
  relative_root_mean_square_difference =
    sqrt(sum(response_difference^2) / sum(accepted_Y^2)),
  correlation = stats::cor(c(reconstructed_Y), c(accepted_Y))
)
if (response_validation[["relative_root_mean_square_difference"]] > 1e-4 ||
    response_validation[["correlation"]] < 0.99999999) {
  stop("Reconstructed selected-gene responses do not match the accepted analysis.")
}

message("Estimating the 3,000-gene vehicle-control correlation matrix")
Sigma <- corpcor::cor.shrink(
  t(Y_cells[, vehicle, drop = FALSE]),
  verbose = FALSE
)
dimnames(Sigma) <- list(selected_genes, selected_genes)
if (any(!is.finite(Sigma)) || max(abs(diag(Sigma) - 1)) > 1e-8) {
  stop("The selected-gene correlation estimate is invalid.")
}

# Use the accepted pseudobulk submatrix after validating its reconstruction.
# This keeps the raw-method sensitivity different only in its feature set and
# its feature-specific shrinkage correlation estimate.
Y <- accepted_Y
processed <- list(
  X = X,
  Y = Y,
  Sigma = Sigma,
  Y_meta = Y_meta,
  selected_genes = selected_table,
  validation = list(
    n_input_sct_features = n_sct_features,
    n_eligible_x_y_sct_genes = nrow(gene_ranking),
    n_analysis_genes = nrow(X),
    n_cells = n_cells,
    n_vehicle_cells = length(vehicle),
    n_treated_cells = length(treated),
    n_treated_groups = ncol(Y),
    group_sizes = setNames(
      as.integer(tabulate(group_index, ncol(Y))), colnames(Y)
    ),
    accepted_response_reconstruction = response_validation
  ),
  parameters = list(
    feature_selection = paste(
      "top 3,000 genes by variance across DMSO-cell SCT Pearson residuals",
      "after intersecting Replogle X and sci-Plex y genes"
    ),
    sctransform_before_gene_selection = TRUE,
    sctransform_return_only_var_genes = FALSE,
    sctransform_seed = 1448145L,
    response_aggregation = "sum of cell-level SCT Pearson residuals",
    covariance = paste(
      "corpcor::cor.shrink across vehicle-cell SCT residuals after",
      "restricting to the exact 3,000 genes"
    )
  ),
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    sciplex_sha256 = sha256_file(sciplex_path),
    accepted_full_sct_sha256 = sha256_file(accepted_path),
    dmso_gene_ranking_sha256 = sha256_file(file.path(
      dirname(processed_output), "dmso_gene_ranking.csv"
    )),
    package_versions = vapply(
      c("Seurat", "SeuratObject", "sctransform", "corpcor",
        "SingleCellExperiment", "Matrix"),
      function(package) as.character(utils::packageVersion(package)),
      character(1L)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)
dir.create(dirname(processed_output), recursive = TRUE, showWarnings = FALSE)
saveRDS(processed, processed_output)
message("Saved selected-gene raw-method input to ",
        normalizePath(processed_output))

rm(processed, Sigma, accepted_Y, reconstructed_Y, response_difference,
   response_validation, group_matrix, Y_cells)
invisible(gc())

message("Loading and restricting the released GWPS dictionary")
gwps_dictionary <- RNAFingerprintingData::LoadPrecomputedDictionary(
  name = "gwps",
  gene_key = "SYMBOL"
)
dictionary_features <- rownames(gwps_dictionary$fingerprints$Lambdas)
missing_dictionary <- setdiff(selected_genes, dictionary_features)
if (length(missing_dictionary)) {
  stop("Selected genes are absent from the released dictionary: ",
       paste(utils::head(missing_dictionary), collapse = ", "))
}
gwps_dictionary$fingerprints$Lambdas <-
  gwps_dictionary$fingerprints$Lambdas[selected_genes, , drop = FALSE]
gwps_dictionary$fingerprints$dists <- lapply(
  gwps_dictionary$fingerprints$dists,
  function(distribution) {
    missing_distribution <- setdiff(selected_genes, rownames(distribution))
    if (length(missing_distribution)) {
      stop("A fingerprint uncertainty distribution is missing selected genes.")
    }
    distribution[selected_genes, , drop = FALSE]
  }
)
if (!identical(
  rownames(gwps_dictionary$fingerprints$Lambdas), selected_genes
)) {
  stop("Restricted dictionary gene order is invalid.")
}

message("Running released/default RNA Fingerprinting on the exact 3,000 genes")
started <- proc.time()[["elapsed"]]
sci_seurat <- RNAFingerprinting::FingerprintCells(
  object = sci_seurat,
  condition_meta = "fingerprint_condition",
  control_class = "Vehicle",
  dictionary = gwps_dictionary,
  group_level = TRUE,
  top = 100,
  mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1")),
  seed.use = 1448145,
  suffix = "rna_fingerprinting"
)
elapsed_seconds <- proc.time()[["elapsed"]] - started

result_columns <- paste0(
  c("top_credible_set", "top_lbf", "all_credible_sets", "all_lbfs", "all_signs"),
  ".rna_fingerprinting"
)
if (!all(result_columns %in% colnames(sci_seurat@meta.data))) {
  stop("The released wrapper did not return all expected metadata columns.")
}
treated_meta <- sci_seurat@meta.data[
  sci_seurat$product_name != "Vehicle",
  c("fingerprint_condition", result_columns),
  drop = FALSE
]
group_meta <- treated_meta[
  !duplicated(treated_meta$fingerprint_condition), , drop = FALSE
]
rownames(group_meta) <- group_meta$fingerprint_condition
group_meta <- group_meta[expected_responses, , drop = FALSE]
if (anyNA(group_meta$fingerprint_condition) ||
    !identical(group_meta$fingerprint_condition, expected_responses)) {
  stop("Could not align RNA Fingerprinting assignments to all responses.")
}
for (label in expected_responses) {
  rows <- treated_meta$fingerprint_condition == label
  for (column in result_columns) {
    values <- unique(treated_meta[[column]][rows])
    if (length(values) != 1L ||
        !identical(values, group_meta[label, column])) {
      stop("RNA Fingerprinting did not propagate a unique ", column,
           " value for ", label, ".")
    }
  }
}

group_sizes <- table(sci_seurat$fingerprint_condition[
  sci_seurat$product_name != "Vehicle"
])
group_sizes <- as.integer(group_sizes[expected_responses])
names(group_sizes) <- expected_responses

official <- list(
  response_names = expected_responses,
  response_meta = Y_meta,
  group_results = group_meta,
  group_sizes = group_sizes,
  selected_genes = selected_table,
  validation = list(
    n_input_genes = nrow(sci_seurat),
    n_sct_features = n_sct_features,
    n_dictionary_features = length(dictionary_features),
    n_shared_features = length(selected_genes),
    n_missing_dictionary_features = 0L,
    missing_dictionary_features = character(),
    n_fingerprints = ncol(gwps_dictionary$fingerprints$Lambdas),
    n_cells = ncol(sci_seurat),
    n_vehicle_cells = sum(sci_seurat$product_name == "Vehicle"),
    n_treated_cells = sum(sci_seurat$product_name != "Vehicle"),
    n_treated_groups = nrow(group_meta)
  ),
  parameters = list(
    feature_selection = paste(
      "top 3,000 genes by variance across DMSO-cell SCT Pearson residuals",
      "after intersecting Replogle X and sci-Plex y genes"
    ),
    sctransform_return_only_var_genes = FALSE,
    fingerprint_group_level = TRUE,
    fingerprint_top = 100L,
    fingerprint_seed = 1448145L,
    control_class = "Vehicle",
    n_control_pcs = 30L,
    susie_L = 10L,
    susie_max_iter = 5000L,
    calibration_draws = 50L
  ),
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    elapsed_seconds = elapsed_seconds,
    sciplex_sha256 = sha256_file(sciplex_path),
    accepted_full_sct_sha256 = sha256_file(accepted_path),
    dmso_gene_ranking_sha256 = sha256_file(file.path(
      dirname(processed_output), "dmso_gene_ranking.csv"
    )),
    processed_3k_sha256 = sha256_file(processed_output),
    rna_fingerprinting_commit = observed_rnaf_commit,
    rna_fingerprinting_data_commit = observed_data_commit,
    package_versions = vapply(
      c("RNAFingerprinting", "RNAFingerprintingData", "gwps", "Seurat",
        "SeuratObject", "sctransform", "irlba", "pbmcapply"),
      function(package) as.character(utils::packageVersion(package)),
      character(1L)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)
dir.create(dirname(official_output), recursive = TRUE, showWarnings = FALSE)
saveRDS(official, official_output)
message("Saved selected-gene RNA Fingerprinting result to ",
        normalizePath(official_output))
