#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: prepare_pc_data.R <processed-data-rds> <sciplex-rds> <output-rds>")
}

processed_path <- normalizePath(args[[1]], mustWork = TRUE)
sciplex_path <- normalizePath(args[[2]], mustWork = TRUE)
output_path <- args[[3]]

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(irlba)
})

sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
}

message("Loading the current processed chemical-screen input")
current <- readRDS(processed_path)
required_names <- c("X", "Y", "Y_meta")
if (!all(required_names %in% names(current))) {
  stop("Processed input must contain: ", paste(required_names, collapse = ", "))
}
final_genes <- rownames(current$X)
if (!identical(final_genes, rownames(current$Y))) {
  stop("The current X and Y gene orders do not match.")
}

message("Reading the public sci-Plex K562 object")
sci_cds <- readRDS(sciplex_path)
counts_mat <- SummarizedExperiment::assay(sci_cds, "counts")
gene_meta <- as.data.frame(SummarizedExperiment::rowData(sci_cds))
rownames(counts_mat) <- gene_meta$gene_short_name
valid_genes <- !is.na(rownames(counts_mat)) & !duplicated(rownames(counts_mat))
counts_mat <- counts_mat[valid_genes, , drop = FALSE]
missing_genes <- setdiff(final_genes, rownames(counts_mat))
if (length(missing_genes)) {
  stop(length(missing_genes), " processed genes are absent from the sci-Plex counts.")
}
counts_mat <- counts_mat[final_genes, , drop = FALSE]

meta_data <- as.data.frame(SummarizedExperiment::colData(sci_cds))
meta_data$drug_dose <- paste(meta_data$product_name, meta_data$dose, sep = "_")
rm(sci_cds, gene_meta, valid_genes, missing_genes)
gc()

message("Recomputing SCTransform residuals on the exact analysis genes")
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
Y_all <- as.matrix(SeuratObject::GetAssayData(
  sci_seurat,
  assay = "SCT",
  layer = "scale.data"
))
if (!identical(rownames(Y_all), final_genes)) {
  stop("SCTransform changed the requested gene order.")
}

vehicle_cells <- colnames(sci_seurat)[sci_seurat$product_name == "Vehicle"]
treated_cells <- colnames(sci_seurat)[sci_seurat$product_name != "Vehicle"]
if (length(vehicle_cells) < 30L) {
  stop("At least 30 vehicle-control cells are required.")
}

message("Learning 30 principal components from vehicle controls")
control_data <- Y_all[, vehicle_cells, drop = FALSE]
control_means <- rowMeans(control_data)
set.seed(1448145)
control_pcs <- irlba::prcomp_irlba(t(control_data), n = 30L)
rng_state_after_control_pca <- .Random.seed
rotation <- control_pcs$rotation
if (nrow(rotation) != length(final_genes)) {
  stop("Control-PC rotation has the wrong number of gene rows.")
}
rownames(rotation) <- final_genes
rm(control_data)
gc()

message("Aggregating raw and control-PC-residualized drug-dose responses")
labels <- as.character(sci_seurat$drug_dose[treated_cells])
label_order <- unique(labels)
grouped_indices <- split(seq_along(labels), labels)
treated_data <- Y_all[, treated_cells, drop = FALSE]
Y_raw <- sapply(label_order, function(label) {
  rowSums(treated_data[, grouped_indices[[label]], drop = FALSE])
})
group_sizes <- vapply(label_order, function(label) {
  length(grouped_indices[[label]])
}, integer(1))

colnames(Y_raw) <- label_order
rownames(Y_raw) <- final_genes

if (!setequal(colnames(Y_raw), colnames(current$Y))) {
  stop("Reconstructed drug-dose labels do not match the current input.")
}
Y_raw <- Y_raw[, colnames(current$Y), drop = FALSE]
group_sizes <- group_sizes[colnames(current$Y)]

raw_difference <- Y_raw - current$Y
raw_validation <- c(
  max_abs_difference = max(abs(raw_difference)),
  root_mean_square_difference = sqrt(mean(raw_difference^2)),
  relative_root_mean_square_difference = sqrt(sum(raw_difference^2) / sum(current$Y^2)),
  correlation = stats::cor(c(Y_raw), c(current$Y))
)
message(
  "Raw-response validation: max abs difference = ",
  format(raw_validation[["max_abs_difference"]], digits = 6),
  "; relative RMS difference = ",
  format(raw_validation[["relative_root_mean_square_difference"]], digits = 6),
  "; correlation = ", format(raw_validation[["correlation"]], digits = 12)
)
if (raw_validation[["relative_root_mean_square_difference"]] > 1e-4 ||
    raw_validation[["correlation"]] < 0.99999999) {
  stop("Reconstructed raw responses do not reproduce the current processed input.")
}

# Start from the exact stored manuscript response so the comparator changes
# only the control-PC projection. This is algebraically identical to
# subtracting each cell's reconstruction and then summing within groups:
# sum_j[(y_j-mu) - R R' (y_j-mu)].
Y_centered <- current$Y - tcrossprod(control_means, group_sizes)
Y_pc <- Y_centered - rotation %*% crossprod(rotation, Y_centered)
colnames(Y_pc) <- colnames(current$Y)
rownames(Y_pc) <- final_genes

pc_projection_fraction <- colSums((Y_centered - Y_pc)^2) / colSums(Y_centered^2)
names(pc_projection_fraction) <- colnames(Y_pc)

result <- list(
  Y_pc = Y_pc,
  Y_meta = current$Y_meta,
  group_sizes = group_sizes,
  control_means = control_means,
  control_rotation = rotation,
  control_sdev = control_pcs$sdev,
  rng_state_after_control_pca = rng_state_after_control_pca,
  pc_projection_fraction = pc_projection_fraction,
  validation = list(
    raw_response = raw_validation,
    n_genes = nrow(Y_pc),
    n_fingerprints = ncol(current$X),
    n_drug_dose_groups = ncol(Y_pc),
    n_vehicle_cells = length(vehicle_cells),
    n_treated_cells = length(treated_cells),
    n_control_pcs = ncol(rotation)
  ),
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    processed_input_sha256 = sha256_file(processed_path),
    sciplex_sha256 = sha256_file(sciplex_path),
    rna_fingerprinting_commit = "4004c8d04c41cdccff22b982411121cc574d5ed1",
    rna_fingerprinting_seed = 1448145,
    package_versions = vapply(
      c("Seurat", "SeuratObject", "sctransform", "irlba", "SingleCellExperiment"),
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, output_path)
message("Saved PC-corrected responses to ", normalizePath(output_path))
