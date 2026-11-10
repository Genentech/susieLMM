#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(corpcor)
  library(RSpectra)
})
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

plain_matrix <- function(x) {
  class(x) <- c("matrix", "array")
  x
}

paths <- analysis_paths()
total_reps <- env_integer("SIGMA_TOTAL_REPS", 1000L)
reps_per_task <- env_integer("SIGMA_REPS_PER_TASK", 5L)
reps_per_pool <- total_reps %/% 2L
chunks_per_pool <- ceiling(reps_per_pool / reps_per_task)
prepared <- readRDS(paths$prepared)
genes <- rownames(prepared$counts)

read_pool <- function(pool) {
  files <- file.path(paths$chunks, sprintf("de_pool%d_chunk%03d.rds", pool, seq_len(chunks_per_pool)))
  missing <- files[!file.exists(files)]
  if (length(missing)) stop("Missing DE chunks: ", paste(missing, collapse = ", "))
  objects <- lapply(files, readRDS)
  z <- do.call(cbind, lapply(objects, `[[`, "z"))
  diagnostics <- do.call(rbind, lapply(objects, `[[`, "diagnostics"))
  if (!identical(rownames(z), genes)) stop("DE gene order differs from prepared data")
  if (ncol(z) != reps_per_pool) stop("Expected ", reps_per_pool, " repetitions for pool ", pool,
                                     "; found ", ncol(z))
  list(z = z, diagnostics = diagnostics)
}

pool1 <- read_pool(1L)
pool2 <- read_pool(2L)
write.csv(rbind(pool1$diagnostics, pool2$diagnostics),
          file.path(paths$root, "de_fit_diagnostics.csv"), row.names = FALSE)

message("Estimating Sigma_DE in each cross-fit pool")
sigma_de_1 <- corpcor::cor.shrink(t(pool1$z), verbose = TRUE)
sigma_de_2 <- corpcor::cor.shrink(t(pool2$z), verbose = TRUE)
dimnames(sigma_de_1) <- dimnames(sigma_de_2) <- list(genes, genes)
sigma_de_1 <- plain_matrix(sigma_de_1)
sigma_de_2 <- plain_matrix(sigma_de_2)
sigma_de <- plain_matrix((sigma_de_1 + sigma_de_2) / 2)

sigma_cell_1 <- plain_matrix(readRDS(file.path(paths$root, "Sigma_cell_fold1.rds")))
sigma_cell_2 <- plain_matrix(readRDS(file.path(paths$root, "Sigma_cell_fold2.rds")))
if (!identical(rownames(sigma_cell_1), genes) || !identical(rownames(sigma_cell_2), genes)) {
  stop("Sigma_cell gene order differs from prepared data")
}
sigma_cell <- plain_matrix((sigma_cell_1 + sigma_cell_2) / 2)

saveRDS(sigma_de_1, file.path(paths$root, "Sigma_DE_fold1.rds"))
saveRDS(sigma_de_2, file.path(paths$root, "Sigma_DE_fold2.rds"))
saveRDS(sigma_de, file.path(paths$root, "Sigma_DE.rds"))
saveRDS(sigma_cell, file.path(paths$root, "Sigma_cell.rds"))

off_diagonal <- function(matrix) matrix[lower.tri(matrix)]
compare_matrices <- function(a, b, label) {
  x <- off_diagonal(a)
  y <- off_diagonal(b)
  data.frame(
    comparison = label,
    pearson_offdiag = stats::cor(x, y),
    spearman_offdiag = stats::cor(x, y, method = "spearman"),
    mae_offdiag = mean(abs(x - y)),
    rmse_offdiag = sqrt(mean((x - y)^2)),
    relative_frobenius = sqrt(sum((a - b)^2) / sum(a^2)),
    mean_abs_a = mean(abs(x)),
    mean_abs_b = mean(abs(y))
  )
}

comparisons <- rbind(
  compare_matrices(sigma_cell, sigma_de, "Sigma_cell vs Sigma_DE"),
  compare_matrices(sigma_cell_1, sigma_cell_2, "Sigma_cell fold1 vs fold2"),
  compare_matrices(sigma_de_1, sigma_de_2, "Sigma_DE fold1 vs fold2"),
  compare_matrices(sigma_cell_1, sigma_de_2, "cross-fit: Sigma_cell fold1 vs Sigma_DE fold2"),
  compare_matrices(sigma_cell_2, sigma_de_1, "cross-fit: Sigma_cell fold2 vs Sigma_DE fold1")
)

k <- min(50L, nrow(sigma_cell) - 1L)
eig_cell <- RSpectra::eigs_sym(sigma_cell, k = k, which = "LA")
eig_de <- RSpectra::eigs_sym(sigma_de, k = k, which = "LA")
eig_cell_1 <- RSpectra::eigs_sym(sigma_cell_1, k = k, which = "LA")
eig_cell_2 <- RSpectra::eigs_sym(sigma_cell_2, k = k, which = "LA")
eig_de_1 <- RSpectra::eigs_sym(sigma_de_1, k = k, which = "LA")
eig_de_2 <- RSpectra::eigs_sym(sigma_de_2, k = k, which = "LA")

eigenvalues <- data.frame(
  component = rep(seq_len(k), 6L),
  matrix = rep(c("Sigma_cell", "Sigma_DE", "Sigma_cell_fold1", "Sigma_cell_fold2",
                 "Sigma_DE_fold1", "Sigma_DE_fold2"), each = k),
  eigenvalue = c(eig_cell$values, eig_de$values, eig_cell_1$values, eig_cell_2$values,
                 eig_de_1$values, eig_de_2$values)
)
write.csv(eigenvalues, file.path(paths$root, "eigenvalues.csv"), row.names = FALSE)

q <- min(20L, k)
canonical <- svd(crossprod(eig_cell$vectors[, seq_len(q), drop = FALSE],
                           eig_de$vectors[, seq_len(q), drop = FALSE]), nu = 0, nv = 0)$d
spectral_summary <- data.frame(
  top_eigenvalue_cell = eig_cell$values[1],
  top_eigenvalue_de = eig_de$values[1],
  top_eigenvalue_ratio_de_to_cell = eig_de$values[1] / eig_cell$values[1],
  top20_eigenvalue_correlation = stats::cor(eig_cell$values[seq_len(q)], eig_de$values[seq_len(q)]),
  mean_squared_canonical_correlation_top20 = mean(canonical^2),
  largest_principal_angle_degrees_top20 = acos(min(canonical)) * 180 / pi
)
write.csv(comparisons, file.path(paths$root, "matrix_comparisons.csv"), row.names = FALSE)
write.csv(spectral_summary, file.path(paths$root, "spectral_summary.csv"), row.names = FALSE)

important <- unique(unlist(lapply(seq_len(min(3L, ncol(eig_cell$vectors))), function(j) {
  order(abs(eig_cell$vectors[, j]), decreasing = TRUE)[seq_len(min(15L, nrow(sigma_cell)))]
})))
important <- important[seq_len(min(30L, length(important)))]
average_subset <- (sigma_cell[important, important] + sigma_de[important, important]) / 2
ordering <- stats::hclust(stats::as.dist(1 - average_subset))$order
important <- important[ordering]
write.csv(data.frame(gene = genes[important]), file.path(paths$root, "heatmap_genes.csv"), row.names = FALSE)

set.seed(20260908L)
lower <- which(lower.tri(sigma_cell), arr.ind = TRUE)
sample_size <- min(100000L, nrow(lower))
sampled <- lower[sample(seq_len(nrow(lower)), sample_size), , drop = FALSE]
scatter_cell <- sigma_cell[sampled]
scatter_de <- sigma_de[sampled]

plot_diagnostics <- function(device_file, device = c("pdf", "png")) {
  device <- match.arg(device)
  if (device == "pdf") grDevices::pdf(device_file, width = 12, height = 10)
  else grDevices::png(device_file, width = 2400, height = 2000, res = 200)
  on.exit(grDevices::dev.off(), add = TRUE)
  layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE), widths = c(1, 1))
  par(mar = c(4.5, 4.5, 3, 1))
  plot(seq_len(k), eig_cell$values, type = "b", pch = 16, col = "#2166AC",
       xlab = "Component", ylab = "Eigenvalue", main = "Leading eigenvalues")
  lines(seq_len(k), eig_de$values, type = "b", pch = 16, col = "#B2182B")
  legend("topright", c(expression(Sigma[cell]), expression(Sigma[DE])),
         col = c("#2166AC", "#B2182B"), pch = 16, lty = 1, bty = "n")
  plot(scatter_cell, scatter_de, pch = 16, cex = 0.25, col = grDevices::adjustcolor("black", 0.12),
       xlab = expression(Sigma[cell]~"off-diagonal"),
       ylab = expression(Sigma[DE]~"off-diagonal"), main = "100,000 gene pairs")
  abline(0, 1, col = "#B2182B", lwd = 2)

  draw_heatmap <- function(matrix, title) {
    values <- matrix[important, important, drop = FALSE]
    limit <- max(abs(c(sigma_cell[important, important], sigma_de[important, important])))
    palette <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
    par(mar = c(8, 8, 3, 1))
    image(seq_along(important), seq_along(important), t(values[nrow(values):1, ]),
          col = palette, zlim = c(-limit, limit), axes = FALSE, xlab = "", ylab = "", main = title)
    axis(1, at = seq_along(important), labels = genes[important], las = 2, cex.axis = 0.45)
    axis(2, at = seq_along(important), labels = rev(genes[important]), las = 2, cex.axis = 0.45)
  }
  draw_heatmap(sigma_cell, expression(Sigma[cell]))
  draw_heatmap(sigma_de, expression(Sigma[DE]))
}

plot_diagnostics(file.path(paths$root, "covariance_comparison.pdf"), "pdf")
plot_diagnostics(file.path(paths$root, "covariance_comparison.png"), "png")
write_session_info(file.path(paths$root, "aggregate_session_info.txt"))
message("Saved final covariance matrices under ", paths$root)
