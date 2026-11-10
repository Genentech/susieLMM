#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop(paste(
    "Usage: prepare.R <jost-data-rds> <asset-dir> [K] [seed] [chunk-size]",
    "[n-reference-genes] [prepare-positive]"
  ))
}

data_path <- normalizePath(args[[1L]], mustWork = TRUE)
asset_dir <- args[[2L]]
k <- if (length(args) >= 3L) as.integer(args[[3L]]) else 5L
seed <- if (length(args) >= 4L) as.integer(args[[4L]]) else 20260910L
chunk_size <- if (length(args) >= 5L) as.integer(args[[5L]]) else 20L
n_reference_genes <- if (length(args) >= 6L &&
                         !toupper(args[[6L]]) %in% c("NA", "ALL")) {
  as.integer(args[[6L]])
} else {
  NA_integer_
}
prepare_positive <- if (length(args) >= 7L) {
  tolower(args[[7L]]) %in% c("1", "true", "yes")
} else {
  FALSE
}

if (is.na(k) || k < 2L) {
  stop("K must be an integer of at least 2.")
}
if (is.na(seed)) {
  stop("seed must be an integer.")
}
if (is.na(chunk_size) || chunk_size < 1L) {
  stop("chunk-size must be a positive integer.")
}
if (!is.na(n_reference_genes) && n_reference_genes < 2L) {
  stop("n-reference-genes must be at least 2 when supplied.")
}

suppressPackageStartupMessages(library(corpcor))

dir.create(asset_dir, recursive = TRUE, showWarnings = FALSE)
cat("Loading Jost analysis data from", data_path, "\n")
dat <- readRDS(data_path)

required <- c("X", "Y_all", "cell_meta")
missing_fields <- setdiff(required, names(dat))
if (length(missing_fields) > 0L) {
  stop("Jost data are missing: ", paste(missing_fields, collapse = ", "))
}
if (ncol(dat$Y_all) != nrow(dat$cell_meta)) {
  stop("Y_all columns and cell_meta rows do not match.")
}
if (!identical(rownames(dat$X), rownames(dat$Y_all))) {
  stop("X and Y_all gene orders differ.")
}

original_n_genes <- nrow(dat$X)
if (!is.na(n_reference_genes)) {
  if (n_reference_genes > original_n_genes) {
    stop("Requested more reference genes than are available.")
  }
  cat("Ranking genes by variance across the Replogle fingerprints\n")
  row_sum <- rowSums(dat$X)
  row_sum_sq <- rowSums(dat$X * dat$X)
  reference_variance <- pmax(
    (row_sum_sq - row_sum^2 / ncol(dat$X)) / (ncol(dat$X) - 1L),
    0
  )
  gene_order <- order(
    -reference_variance, rownames(dat$X), method = "radix"
  )
  selected_index <- gene_order[seq_len(n_reference_genes)]
  selected_genes <- rownames(dat$X)[selected_index]
  gene_ranking <- data.frame(
    gene = rownames(dat$X)[gene_order],
    reference_variance = reference_variance[gene_order],
    rank = seq_along(gene_order),
    selected = seq_along(gene_order) <= n_reference_genes,
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    gene_ranking, file.path(asset_dir, "reference_gene_ranking.csv"),
    row.names = FALSE
  )
  dat$X <- dat$X[selected_genes, , drop = FALSE]
  dat$Y_all <- dat$Y_all[selected_genes, , drop = FALSE]
  rm(row_sum, row_sum_sq, reference_variance, gene_order, selected_index,
     selected_genes, gene_ranking)
  invisible(gc())
  cat("Selected", nrow(dat$X), "genes without using the Jost outcomes\n")
}

saveRDS(dat$X, file.path(asset_dir, "selected_X.rds"), compress = FALSE)
if (prepare_positive) {
  writeLines("true", file.path(asset_dir, "compute_standard_susie.flag"))
}

ntc_index <- which(dat$cell_meta$is_ntc %in% TRUE)
if (length(ntc_index) < k) {
  stop("There are fewer NTC cells than folds.")
}

set.seed(seed)
fold <- sample(rep(seq_len(k), length.out = length(ntc_index)))
manifest <- data.frame(
  crossfit_task = seq_along(ntc_index),
  cell_index = ntc_index,
  cell_name = as.character(dat$cell_meta$cell_name[ntc_index]),
  fold = fold,
  stringsAsFactors = FALSE
)

if (!identical(as.character(colnames(dat$Y_all)[manifest$cell_index]),
               manifest$cell_name)) {
  stop("cell_meta and Y_all cell names are not aligned.")
}

saveRDS(manifest, file.path(asset_dir, "ntc_fold_manifest.rds"))
writeLines(as.character(nrow(manifest)), file.path(asset_dir, "n_ntc.txt"))

fold_counts <- as.data.frame(table(manifest$fold), stringsAsFactors = FALSE)
names(fold_counts) <- c("fold", "n_held_out_ntc")
fold_counts$fold <- as.integer(fold_counts$fold)
fold_counts$n_training_ntc <- nrow(manifest) - fold_counts$n_held_out_ntc
utils::write.csv(fold_counts, file.path(asset_dir, "fold_counts.csv"),
                 row.names = FALSE)

chunk_rows <- lapply(seq_len(k), function(fold_id) {
  n_fold <- sum(manifest$fold == fold_id)
  starts <- seq.int(1L, n_fold, by = chunk_size)

  data.frame(
    fold = fold_id,
    local_start = starts,
    local_end = pmin(starts + chunk_size - 1L, n_fold),
    stringsAsFactors = FALSE
  )
})
chunk_manifest <- do.call(rbind, chunk_rows)
chunk_manifest$chunk_task <- seq_len(nrow(chunk_manifest))
chunk_manifest$n_cells <- chunk_manifest$local_end - chunk_manifest$local_start + 1L
chunk_manifest <- chunk_manifest[, c(
  "chunk_task", "fold", "local_start", "local_end", "n_cells"
)]
saveRDS(chunk_manifest, file.path(asset_dir, "chunk_manifest.rds"))
utils::write.csv(chunk_manifest, file.path(asset_dir, "chunk_manifest.csv"),
                 row.names = FALSE)
writeLines(as.character(nrow(chunk_manifest)), file.path(asset_dir, "n_chunks.txt"))

cat("Centering the common design matrix once\n")
X_centered <- scale(dat$X, center = TRUE, scale = FALSE)

for (fold_id in seq_len(k)) {
  held_out <- manifest$cell_index[manifest$fold == fold_id]
  training <- setdiff(ntc_index, held_out)
  cat(sprintf(
    "Fold %d/%d: estimating Sigma from %d NTCs; holding out %d NTCs\n",
    fold_id, k, length(training), length(held_out)
  ))

  training_matrix <- t(as.matrix(dat$Y_all[, training, drop = FALSE]))
  Sigma <- corpcor::cor.shrink(training_matrix, verbose = FALSE)
  rm(training_matrix)

  if (!identical(dim(Sigma), c(nrow(dat$X), nrow(dat$X)))) {
    stop("Unexpected Sigma dimension in fold ", fold_id, ".")
  }
  if (any(!is.finite(Sigma))) {
    stop("Sigma contains non-finite values in fold ", fold_id, ".")
  }
  if (max(abs(diag(Sigma) - 1)) > 1e-8) {
    stop("Sigma diagonal is not one in fold ", fold_id, ".")
  }

  cat("Eigendecomposing fold", fold_id, "and rotating X and held-out y vectors\n")
  eig <- eigen(Sigma, symmetric = TRUE)
  if (min(eig$values) < -1e-5) {
    stop("Sigma is not positive semidefinite in fold ", fold_id, ".")
  }
  lambda <- pmax(eig$values, 0)
  X_tilde <- crossprod(eig$vectors, X_centered)

  Y_raw <- as.matrix(dat$Y_all[, held_out, drop = FALSE])
  Y_held_out <- sweep(Y_raw, 2L, colMeans(Y_raw), FUN = "-")
  y_variance <- colSums(Y_held_out^2) / (nrow(Y_held_out) - 1L)
  Y_tilde <- crossprod(eig$vectors, Y_held_out)

  fold_asset <- list(
    fold = fold_id,
    lambda = lambda,
    X_tilde = X_tilde,
    Y_raw = Y_raw,
    Y_tilde = Y_tilde,
    y_variance = y_variance,
    cell_index = held_out,
    cell_name = as.character(dat$cell_meta$cell_name[held_out]),
    perturbation_names = colnames(dat$X)
  )
  asset_path <- file.path(asset_dir, sprintf("rotated_fold_%02d.rds", fold_id))
  saveRDS(fold_asset, asset_path, compress = FALSE)
  saveRDS(Sigma, file.path(asset_dir, sprintf("Sigma_fold_%02d.rds", fold_id)),
          compress = FALSE)

  rm(Sigma, eig, lambda, X_tilde, Y_raw, Y_held_out, Y_tilde, y_variance,
     fold_asset)
  invisible(gc())
}

if (prepare_positive) {
  positive_index <- which(
    !(dat$cell_meta$is_ntc %in% TRUE) &
      as.character(dat$cell_meta$true_gene) %in% colnames(dat$X)
  )
  if (length(positive_index) < 1L) {
    stop("No positive-control cells have targets in the reference dictionary.")
  }

  cat("Estimating the all-NTC covariance for", length(positive_index),
      "positive-control cells\n")
  ntc_matrix <- t(as.matrix(dat$Y_all[, ntc_index, drop = FALSE]))
  Sigma_all_ntc <- corpcor::cor.shrink(ntc_matrix, verbose = FALSE)
  rm(ntc_matrix)
  eig_all_ntc <- eigen(Sigma_all_ntc, symmetric = TRUE)
  if (min(eig_all_ntc$values) < -1e-5) {
    stop("The all-NTC covariance estimate is not positive semidefinite.")
  }
  lambda_all_ntc <- pmax(eig_all_ntc$values, 0)
  X_tilde_all_ntc <- crossprod(eig_all_ntc$vectors, X_centered)

  Y_positive_raw <- as.matrix(dat$Y_all[, positive_index, drop = FALSE])
  Y_positive_centered <- sweep(
    Y_positive_raw, 2L, colMeans(Y_positive_raw), FUN = "-"
  )
  y_positive_variance <- colSums(Y_positive_centered^2) /
    (nrow(Y_positive_centered) - 1L)
  Y_positive_tilde <- crossprod(eig_all_ntc$vectors, Y_positive_centered)

  positive_starts <- seq.int(1L, length(positive_index), by = chunk_size)
  positive_manifest <- data.frame(
    chunk_task = seq_along(positive_starts),
    local_start = positive_starts,
    local_end = pmin(
      positive_starts + chunk_size - 1L, length(positive_index)
    ),
    stringsAsFactors = FALSE
  )
  positive_manifest$n_cells <-
    positive_manifest$local_end - positive_manifest$local_start + 1L
  saveRDS(
    positive_manifest, file.path(asset_dir, "positive_chunk_manifest.rds")
  )
  utils::write.csv(
    positive_manifest, file.path(asset_dir, "positive_chunk_manifest.csv"),
    row.names = FALSE
  )
  writeLines(
    as.character(nrow(positive_manifest)),
    file.path(asset_dir, "n_positive_chunks.txt")
  )

  positive_model_asset <- list(
    lambda = lambda_all_ntc,
    X_tilde = X_tilde_all_ntc,
    perturbation_names = colnames(dat$X),
    n_genes = nrow(dat$X),
    n_positive = length(positive_index)
  )
  saveRDS(
    positive_model_asset,
    file.path(asset_dir, "positive_model_asset.rds"),
    compress = FALSE
  )
  saveRDS(
    Sigma_all_ntc, file.path(asset_dir, "Sigma_all_ntc.rds"),
    compress = FALSE
  )

  for (chunk_task in positive_manifest$chunk_task) {
    row <- positive_manifest[positive_manifest$chunk_task == chunk_task, ]
    columns <- seq.int(row$local_start[[1L]], row$local_end[[1L]])
    chunk_asset <- list(
      chunk_task = chunk_task,
      cell_index = positive_index[columns],
      cell_name = as.character(dat$cell_meta$cell_name[positive_index[columns]]),
      true_gene = as.character(dat$cell_meta$true_gene[positive_index[columns]]),
      Y_raw = Y_positive_raw[, columns, drop = FALSE],
      Y_tilde = Y_positive_tilde[, columns, drop = FALSE],
      y_variance = y_positive_variance[columns]
    )
    saveRDS(
      chunk_asset,
      file.path(asset_dir, sprintf("positive_chunk_%04d.rds", chunk_task)),
      compress = FALSE
    )
  }

  rm(Sigma_all_ntc, eig_all_ntc, lambda_all_ntc, X_tilde_all_ntc,
     Y_positive_raw, Y_positive_centered, Y_positive_tilde,
     y_positive_variance, positive_model_asset)
  invisible(gc())
}

metadata <- list(
  data_path = data_path,
  k = k,
  seed = seed,
  chunk_size = chunk_size,
  n_chunks = nrow(chunk_manifest),
  n_ntc = nrow(manifest),
  n_genes = nrow(dat$X),
  original_n_genes = original_n_genes,
  gene_selection_method = if (is.na(n_reference_genes)) {
    "all common genes"
  } else {
    "top variance across Replogle fingerprint columns"
  },
  requested_n_reference_genes = n_reference_genes,
  positive_assets_prepared = prepare_positive,
  n_fingerprints = ncol(dat$X),
  perturbation_names = colnames(dat$X),
  fold_counts = fold_counts,
  created_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  corpcor_version = as.character(utils::packageVersion("corpcor"))
)
saveRDS(metadata, file.path(asset_dir, "crossfit_metadata.rds"))

cat("Cross-fitting assets written to", normalizePath(asset_dir), "\n")
cat("Prepared", nrow(chunk_manifest), "worker chunks for", nrow(manifest),
    "held-out NTC cells\n")
