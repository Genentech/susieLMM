#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: bootstrap_data.R <download-dir> <gwps-library> <output-rds>")
}

download_dir <- normalizePath(args[[1L]], mustWork = TRUE)
gwps_library <- normalizePath(args[[2L]], mustWork = TRUE)
output_path <- args[[3L]]

.libPaths(c(gwps_library, .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(stringr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# SCTransform routes both model fitting and dense centering through future. Its
# later centering closure is approximately 25 GiB, so keep this one-time data
# reconstruction sequential rather than replicating that object across workers.
# The object is well within the dedicated 120 GiB Slurm allocation.
options(future.globals.maxSize = Inf)
future::plan(future::sequential)

validate_data <- function(dat) {
  required <- c("X", "Y_all", "cell_meta")
  if (!all(required %in% names(dat))) {
    stop("Prepared Jost data are missing required fields.")
  }
  expected_x <- c(7559L, 4098L)
  expected_y <- c(7559L, 19587L)
  if (!identical(dim(dat$X), expected_x)) {
    stop("Unexpected X dimensions: ", paste(dim(dat$X), collapse = " x "))
  }
  if (!identical(dim(dat$Y_all), expected_y)) {
    stop("Unexpected Y_all dimensions: ", paste(dim(dat$Y_all), collapse = " x "))
  }
  if (nrow(dat$cell_meta) != ncol(dat$Y_all)) {
    stop("cell_meta and Y_all are not aligned.")
  }
  if (sum(dat$cell_meta$is_ntc %in% TRUE) != 2110L) {
    stop("Expected exactly 2,110 NTC cells.")
  }
  if (!identical(rownames(dat$X), rownames(dat$Y_all))) {
    stop("X and Y_all gene orders differ.")
  }
  if (!identical(colnames(dat$Y_all), as.character(dat$cell_meta$cell_name))) {
    stop("Y_all and cell_meta cell orders differ.")
  }
  invisible(TRUE)
}

if (file.exists(output_path)) {
  cat("Validating existing prepared data at", output_path, "\n")
  existing <- readRDS(output_path)
  validate_data(existing)
  cat("Existing Jost data passed validation; nothing to rebuild.\n")
  quit(save = "no", status = 0L)
}

files <- c(
  matrix = "GSE132080_10X_matrix.mtx.gz",
  barcodes = "GSE132080_10X_barcodes.tsv.gz",
  genes = "GSE132080_10X_genes.tsv.gz",
  metadata = "GSE132080_cell_identities.csv.gz"
)
paths <- file.path(download_dir, files)
names(paths) <- names(files)
if (!all(file.exists(paths))) {
  stop("One or more required GSE132080 files are missing from ", download_dir)
}

cat("Reading GSE132080 count matrix and metadata\n")
counts <- Seurat::ReadMtx(
  mtx = paths[["matrix"]],
  cells = paths[["barcodes"]],
  features = paths[["genes"]]
)
meta_data <- utils::read.csv(paths[["metadata"]], stringsAsFactors = FALSE)
rownames(meta_data) <- meta_data$cell_barcode

jost <- SeuratObject::CreateSeuratObject(counts = counts, meta.data = meta_data)
keep <- jost$number_of_cells == 1 &
  !is.na(jost$guide_identity) &
  jost$guide_identity != "*"
jost <- subset(jost, cells = colnames(jost)[keep])
jost$gene <- stringr::str_extract(jost$guide_identity, "^[^_]+")

cat("Running SCTransform with all genes retained\n")
jost <- Seurat::SCTransform(
  jost,
  return.only.var.genes = FALSE,
  verbose = TRUE
)

cat("Loading the ten installed GWPS fingerprint components\n")
fingerprint_parts <- lapply(seq_len(10L), function(i) {
  object_name <- paste0("gwps_fingerprints", i)
  holder <- new.env(parent = emptyenv())
  utils::data(list = object_name, package = "gwps", envir = holder)
  if (!exists(object_name, envir = holder, inherits = FALSE)) {
    stop("Could not load ", object_name, " from the installed gwps package.")
  }
  get(object_name, envir = holder, inherits = FALSE)[[1L]]
})
X_raw <- do.call(cbind, fingerprint_parts)
rm(fingerprint_parts)
invisible(gc())

symbols <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = rownames(X_raw),
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)
keep_genes <- which(!is.na(symbols) & !duplicated(symbols))
X_raw <- X_raw[keep_genes, , drop = FALSE]
rownames(X_raw) <- unname(symbols[keep_genes])

query_data <- SeuratObject::LayerData(jost, assay = "SCT", layer = "scale.data")
common_genes <- intersect(rownames(X_raw), rownames(query_data))
X <- as.matrix(X_raw[common_genes, , drop = FALSE])
Y_all <- as.matrix(query_data[common_genes, , drop = FALSE])

cell_meta <- data.frame(
  cell_name = colnames(jost),
  true_gene = as.character(jost$gene),
  is_ntc = as.character(jost$gene) == "neg",
  stringsAsFactors = FALSE
)

dat <- list(
  X = X,
  Y_all = Y_all,
  cell_meta = cell_meta,
  provenance = list(
    geo_accession = "GSE132080",
    seurat_version = as.character(utils::packageVersion("Seurat")),
    sctransform_version = as.character(utils::packageVersion("sctransform")),
    gwps_version = as.character(utils::packageVersion("gwps")),
    annotationdbi_version = as.character(utils::packageVersion("AnnotationDbi")),
    org_hs_eg_db_version = as.character(utils::packageVersion("org.Hs.eg.db")),
    created_at = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
)
validate_data(dat)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
temporary_path <- paste0(output_path, ".tmp")
saveRDS(dat, temporary_path, compress = FALSE)
if (!file.rename(temporary_path, output_path)) {
  stop("Failed to move prepared data to ", output_path)
}
cat("Prepared and validated Jost data at", normalizePath(output_path), "\n")
