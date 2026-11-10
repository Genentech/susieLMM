#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop(paste(
    "Usage: official_pipeline.R <library-dir> <sciplex-rds>",
    "<processed-data-rds> <rna-fingerprinting-source-dir>",
    "<rna-fingerprinting-data-source-dir> <output-rds>"
  ))
}

library_dir <- normalizePath(args[[1]], mustWork = TRUE)
sciplex_path <- normalizePath(args[[2]], mustWork = TRUE)
processed_path <- normalizePath(args[[3]], mustWork = TRUE)
rnaf_source <- normalizePath(args[[4]], mustWork = TRUE)
rnaf_data_source <- normalizePath(args[[5]], mustWork = TRUE)
output_path <- args[[6]]
.libPaths(c(library_dir, .libPaths()))

suppressPackageStartupMessages({
  library(RNAFingerprinting)
  library(RNAFingerprintingData)
  library(Seurat)
  library(SingleCellExperiment)
})

expected_rnaf_commit <- "4004c8d04c41cdccff22b982411121cc574d5ed1"
expected_data_commit <- "92ac7f5a8dcf35cc4a4d44a14115eb3e78ab429b"

git_commit <- function(path) {
  trimws(system2("git", c("-C", shQuote(path), "rev-parse", "HEAD"),
                 stdout = TRUE)[[1]])
}

observed_rnaf_commit <- git_commit(rnaf_source)
observed_data_commit <- git_commit(rnaf_data_source)
if (observed_rnaf_commit != expected_rnaf_commit) {
  stop("Expected RNA Fingerprinting commit ", expected_rnaf_commit,
       "; observed ", observed_rnaf_commit, ".")
}
if (observed_data_commit != expected_data_commit) {
  stop("Expected RNA Fingerprinting Data commit ", expected_data_commit,
       "; observed ", observed_data_commit, ".")
}

sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
}

message("Reading the manuscript response keys")
current <- readRDS(processed_path)
if (!all(c("Y", "Y_meta") %in% names(current))) {
  stop("Processed input must contain Y and Y_meta.")
}
expected_responses <- colnames(current$Y)
expected_meta <- current$Y_meta
rm(current)
gc()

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
required_meta <- c("product_name", "dose")
if (!all(required_meta %in% names(meta_data))) {
  stop("The sci-Plex metadata must contain product_name and dose.")
}
meta_data$fingerprint_condition <- ifelse(
  meta_data$product_name == "Vehicle",
  "Vehicle",
  paste(meta_data$product_name, meta_data$dose, sep = "_")
)
rm(sci_cds, gene_meta, gene_symbols, valid_genes)
gc()

treated_labels <- unique(meta_data$fingerprint_condition[
  meta_data$product_name != "Vehicle"
])
if (length(treated_labels) != 752L) {
  stop("Expected 752 treated drug-dose groups; found ",
       length(treated_labels), ".")
}
if (!setequal(treated_labels, expected_responses)) {
  stop("The public sci-Plex treatment labels do not match the manuscript input.")
}
if (sum(meta_data$product_name == "Vehicle") < 30L) {
  stop("At least 30 vehicle-control cells are required.")
}

message(
  "Running SCTransform on all ", nrow(counts_mat), " uniquely named genes and ",
  ncol(counts_mat), " cells (no dictionary-based feature prefiltering)"
)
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
gc()
sci_seurat <- Seurat::SCTransform(
  sci_seurat,
  return.only.var.genes = FALSE,
  seed.use = 1448145,
  verbose = TRUE
)

sct_features <- rownames(SeuratObject::GetAssayData(
  sci_seurat,
  assay = "SCT",
  layer = "scale.data"
))
message("Loading the released GWPS dictionary through RNAFingerprintingData")
gwps_dictionary <- RNAFingerprintingData::LoadPrecomputedDictionary(
  name = "gwps",
  gene_key = "SYMBOL"
)
dictionary_features <- rownames(gwps_dictionary$fingerprints$Lambdas)
shared_features <- intersect(dictionary_features, sct_features)
missing_features <- setdiff(dictionary_features, sct_features)
if (length(shared_features) < 0.75 * length(dictionary_features)) {
  stop("Fewer than 75% of released dictionary features are in the SCT assay.")
}
if (ncol(gwps_dictionary$fingerprints$Lambdas) != 4098L) {
  stop("Expected 4,098 released GWPS fingerprints; found ",
       ncol(gwps_dictionary$fingerprints$Lambdas), ".")
}

message(
  "Calling the released end-to-end group-level FingerprintCells wrapper with ",
  length(shared_features), " shared genes"
)
start_time <- proc.time()[["elapsed"]]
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
elapsed_seconds <- proc.time()[["elapsed"]] - start_time

result_columns <- paste0(
  c("top_credible_set", "top_lbf", "all_credible_sets", "all_lbfs", "all_signs"),
  ".rna_fingerprinting"
)
if (!all(result_columns %in% colnames(sci_seurat@meta.data))) {
  stop("The official wrapper did not return all expected metadata columns.")
}

treated_meta <- sci_seurat@meta.data[
  sci_seurat$product_name != "Vehicle",
  c("fingerprint_condition", result_columns),
  drop = FALSE
]
group_meta <- treated_meta[!duplicated(treated_meta$fingerprint_condition), , drop = FALSE]
rownames(group_meta) <- group_meta$fingerprint_condition
group_meta <- group_meta[expected_responses, , drop = FALSE]
if (anyNA(group_meta$fingerprint_condition) ||
    !identical(group_meta$fingerprint_condition, expected_responses)) {
  stop("Could not align official group-level assignments to all manuscript responses.")
}

for (label in expected_responses) {
  rows <- treated_meta$fingerprint_condition == label
  for (column in result_columns) {
    values <- unique(treated_meta[[column]][rows])
    if (length(values) != 1L || !identical(values, group_meta[label, column])) {
      stop("The wrapper did not propagate a unique ", column,
           " value for group ", label, ".")
    }
  }
}

group_sizes <- table(sci_seurat$fingerprint_condition[
  sci_seurat$product_name != "Vehicle"
])
group_sizes <- as.integer(group_sizes[expected_responses])
names(group_sizes) <- expected_responses

result <- list(
  response_names = expected_responses,
  response_meta = expected_meta,
  group_results = group_meta,
  group_sizes = group_sizes,
  validation = list(
    n_input_genes = length(rownames(sci_seurat)),
    n_sct_features = length(sct_features),
    n_dictionary_features = length(dictionary_features),
    n_shared_features = length(shared_features),
    n_missing_dictionary_features = length(missing_features),
    missing_dictionary_features = missing_features,
    n_fingerprints = ncol(gwps_dictionary$fingerprints$Lambdas),
    n_cells = ncol(sci_seurat),
    n_vehicle_cells = sum(sci_seurat$product_name == "Vehicle"),
    n_treated_cells = sum(sci_seurat$product_name != "Vehicle"),
    n_treated_groups = nrow(group_meta)
  ),
  parameters = list(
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
    processed_input_sha256 = sha256_file(processed_path),
    rna_fingerprinting_commit = observed_rnaf_commit,
    rna_fingerprinting_data_commit = observed_data_commit,
    package_versions = vapply(
      c("RNAFingerprinting", "RNAFingerprintingData", "gwps", "Seurat",
        "SeuratObject", "sctransform", "irlba", "pbmcapply"),
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, output_path)
message("Saved official pipeline result to ", normalizePath(output_path))
