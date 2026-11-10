#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: prepare_inputs.R <gwps-library> <sciplex-rds> <output-rds>")
}

gwps_lib <- normalizePath(args[[1]], mustWork = TRUE)
sciplex_path <- normalizePath(args[[2]], mustWork = TRUE)
output_path <- args[[3]]

.libPaths(c(gwps_lib, .libPaths()))

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(Seurat)
  library(SingleCellExperiment)
  library(corpcor)
})

message("Loading the precomputed GWPS fingerprint matrices")
gwps_index <- utils::data(package = "gwps")$results
fingerprint_items <- gwps_index[
  grepl("^gwps_fingerprints[0-9]*$", gwps_index[, "Item"]),
  "Item"
]
if (length(fingerprint_items) == 0L) {
  stop("No gwps_fingerprints objects were found in the gwps data package.")
}

fingerprint_number <- function(x) {
  suffix <- sub("^gwps_fingerprints", "", x)
  ifelse(nchar(suffix) == 0L, 1L, as.integer(suffix))
}
fingerprint_items <- fingerprint_items[order(fingerprint_number(fingerprint_items))]

fingerprint_env <- new.env(parent = emptyenv())
fingerprint_parts <- lapply(fingerprint_items, function(item) {
  utils::data(list = item, package = "gwps", envir = fingerprint_env)
  get(item, envir = fingerprint_env, inherits = FALSE)[[1]]
})
X_raw <- do.call(cbind, fingerprint_parts)
rm(fingerprint_parts, fingerprint_env)
gc()

message("Converting GWPS Ensembl row identifiers to gene symbols")
symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = rownames(X_raw),
  keytype = "ENSEMBL",
  column = "SYMBOL"
)
keep_symbols <- which(!is.na(symbols) & !duplicated(symbols))
X_raw <- X_raw[keep_symbols, , drop = FALSE]
rownames(X_raw) <- unname(symbols[keep_symbols])

message("Reading the public sci-Plex K562 object")
sci_cds <- readRDS(sciplex_path)

counts_mat <- SummarizedExperiment::assay(sci_cds, "counts")
gene_meta <- as.data.frame(SummarizedExperiment::rowData(sci_cds))
rownames(counts_mat) <- gene_meta$gene_short_name
valid_genes <- !is.na(rownames(counts_mat)) & !duplicated(rownames(counts_mat))
counts_mat <- counts_mat[valid_genes, , drop = FALSE]

common_genes <- intersect(rownames(X_raw), rownames(counts_mat))
message("Found ", length(common_genes), " overlapping genes")
X <- as.matrix(X_raw[common_genes, , drop = FALSE])
counts_mat <- counts_mat[common_genes, , drop = FALSE]

meta_data <- as.data.frame(SummarizedExperiment::colData(sci_cds))
meta_data$drug_dose <- paste(meta_data$product_name, meta_data$dose, sep = "_")
rm(sci_cds, gene_meta, X_raw)
gc()

message("Computing Pearson residuals with SCTransform")
options(future.globals.maxSize = 10 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) {
  future::plan("sequential")
}
sci_seurat <- SeuratObject::CreateSeuratObject(
  counts = counts_mat,
  meta.data = meta_data
)
rm(counts_mat, meta_data)
gc()
sci_seurat <- Seurat::SCTransform(
  sci_seurat,
  return.only.var.genes = FALSE
)
Y_all <- SeuratObject::GetAssayData(
  sci_seurat,
  assay = "SCT",
  layer = "scale.data"
)

message("Estimating the vehicle-control gene correlation matrix")
vehicle_cells <- colnames(sci_seurat)[sci_seurat$product_name == "Vehicle"]
X_ntc <- t(as.matrix(Y_all[, vehicle_cells, drop = FALSE]))
Sigma <- corpcor::cor.shrink(X_ntc)
rm(X_ntc)
gc()

message("Constructing the 752 treated drug-dose pseudobulk responses")
treated_cells <- colnames(sci_seurat)[sci_seurat$product_name != "Vehicle"]
drug_dose_combos <- unique(sci_seurat$drug_dose[treated_cells])
Y_combinations <- sapply(drug_dose_combos, function(combo) {
  combo_cells <- treated_cells[sci_seurat$drug_dose[treated_cells] == combo]
  rowSums(Y_all[, combo_cells, drop = FALSE])
})

final_genes <- intersect(rownames(X), rownames(Y_combinations))
X_final <- X[final_genes, , drop = FALSE]
Y_final <- Y_combinations[final_genes, , drop = FALSE]
Sigma_final <- Sigma[final_genes, final_genes, drop = FALSE]

meta_subset <- sci_seurat@meta.data[sci_seurat@meta.data$product_name != "Vehicle", ]
Y_meta <- meta_subset[!duplicated(meta_subset$drug_dose), ]
cols_to_keep <- intersect(
  colnames(Y_meta),
  c("drug_dose", "product_name", "dose", "pathway", "target", "vehicle")
)
Y_meta <- Y_meta[, cols_to_keep, drop = FALSE]
rownames(Y_meta) <- Y_meta$drug_dose
Y_meta <- Y_meta[colnames(Y_final), , drop = FALSE]

if (ncol(Y_final) != 752L) {
  stop("Expected 752 treated drug-dose responses; found ", ncol(Y_final), ".")
}
if (!identical(rownames(X_final), rownames(Y_final)) ||
    !identical(rownames(X_final), rownames(Sigma_final))) {
  stop("The processed X, Y, and Sigma gene orders do not match.")
}

sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
}

data <- list(
  X = X_final,
  Y = Y_final,
  Sigma = Sigma_final,
  Y_meta = Y_meta,
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    sciplex_sha256 = sha256_file(sciplex_path),
    package_versions = vapply(
      c("Seurat", "SeuratObject", "sctransform", "corpcor",
        "SingleCellExperiment", "AnnotationDbi", "org.Hs.eg.db", "gwps"),
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(data, output_path)
message("Saved processed input to ", normalizePath(output_path))
