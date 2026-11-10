#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: prepare_full_sct_raw.R <processed-data-rds> <sciplex-rds> <output-rds>")
}

processed_path <- normalizePath(args[[1]], mustWork = TRUE)
sciplex_path <- normalizePath(args[[2]], mustWork = TRUE)
output_path <- args[[3]]

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(Matrix)
  library(corpcor)
})

sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
}

message("Reading the existing design, response keys, and annotations")
current <- readRDS(processed_path)
if (!all(c("X", "Y", "Y_meta") %in% names(current))) {
  stop("Processed input must contain X, Y, and Y_meta.")
}
X <- current$X
required_genes <- rownames(X)
expected_responses <- colnames(current$Y)
Y_meta <- current$Y_meta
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
if (!all(c("product_name", "dose") %in% names(meta_data))) {
  stop("The sci-Plex metadata must contain product_name and dose.")
}
meta_data$response_name <- ifelse(
  meta_data$product_name == "Vehicle",
  "Vehicle",
  paste(meta_data$product_name, meta_data$dose, sep = "_")
)
rm(sci_cds, gene_meta, gene_symbols, valid_genes)
gc()

treated_responses <- unique(meta_data$response_name[
  meta_data$product_name != "Vehicle"
])
if (length(treated_responses) != 752L ||
    !setequal(treated_responses, expected_responses)) {
  stop("The 752 public sci-Plex treatment labels do not match the manuscript input.")
}

message(
  "Running SCTransform before restricting to the ", length(required_genes),
  " design genes"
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

sct_data <- SeuratObject::GetAssayData(
  sci_seurat,
  assay = "SCT",
  layer = "scale.data"
)
missing_genes <- setdiff(required_genes, rownames(sct_data))
if (length(missing_genes)) {
  stop(
    "The full-object SCT assay is missing ", length(missing_genes),
    " design genes; first: ", paste(utils::head(missing_genes), collapse = ", ")
  )
}

message("Retaining only the design-aligned SCT residual matrix")
Y_cells <- as.matrix(sct_data[required_genes, , drop = FALSE])
cell_meta <- sci_seurat@meta.data[, c("product_name", "response_name"), drop = FALSE]
n_sct_features <- nrow(sct_data)
n_cells <- ncol(sci_seurat)
rm(sct_data, sci_seurat)
gc()

message("Constructing treated drug-dose pseudobulk responses")
treated <- which(cell_meta$product_name != "Vehicle")
group_index <- match(cell_meta$response_name[treated], expected_responses)
if (anyNA(group_index)) {
  stop("At least one treated cell could not be assigned to an expected response.")
}
group_matrix <- Matrix::sparseMatrix(
  i = treated,
  j = group_index,
  x = 1,
  dims = c(ncol(Y_cells), length(expected_responses)),
  dimnames = list(colnames(Y_cells), expected_responses)
)
Y <- as.matrix(Y_cells %*% group_matrix)
if (!identical(colnames(Y), expected_responses)) {
  stop("Pseudobulk responses were not produced in the expected order.")
}
rm(group_matrix)
gc()

message("Estimating the vehicle-control gene correlation matrix")
vehicle <- which(cell_meta$product_name == "Vehicle")
if (length(vehicle) < 30L) {
  stop("At least 30 vehicle cells are required.")
}
Sigma <- corpcor::cor.shrink(t(Y_cells[, vehicle, drop = FALSE]))
dimnames(Sigma) <- list(required_genes, required_genes)

if (!identical(rownames(X), rownames(Y)) ||
    !identical(rownames(X), rownames(Sigma)) ||
    !identical(colnames(Y), rownames(Y_meta))) {
  stop("X, Y, Sigma, and Y_meta are not in a common gene/response order.")
}

result <- list(
  X = X,
  Y = Y,
  Sigma = Sigma,
  Y_meta = Y_meta,
  validation = list(
    n_input_genes = n_sct_features,
    n_analysis_genes = nrow(X),
    n_cells = n_cells,
    n_vehicle_cells = length(vehicle),
    n_treated_cells = length(treated),
    n_treated_groups = ncol(Y),
    group_sizes = setNames(as.integer(tabulate(group_index, ncol(Y))), colnames(Y))
  ),
  parameters = list(
    sctransform_before_gene_intersection = TRUE,
    sctransform_return_only_var_genes = FALSE,
    sctransform_seed = 1448145L,
    response_aggregation = "sum of cell-level SCT Pearson residuals",
    covariance = "corpcor::cor.shrink across vehicle-cell SCT residuals"
  ),
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    sciplex_sha256 = sha256_file(sciplex_path),
    original_processed_input_sha256 = sha256_file(processed_path),
    package_versions = vapply(
      c("Seurat", "SeuratObject", "sctransform", "corpcor",
        "SingleCellExperiment", "Matrix"),
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, output_path)
message("Saved full-object-SCT raw-response input to ", normalizePath(output_path))
