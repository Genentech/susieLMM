#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(RSpectra))
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

plain_matrix <- function(x) {
  class(x) <- c("matrix", "array")
  x
}

unshrink <- function(x) {
  lambda <- as.numeric(attr(x, "lambda"))
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 || lambda >= 1) {
    stop("Matrix lacks a valid corpcor shrinkage intensity")
  }
  x <- plain_matrix(x)
  (x - lambda * diag(nrow(x))) / (1 - lambda)
}

paths <- analysis_paths()
read_matrix <- function(name) readRDS(file.path(paths$root, paste0(name, ".rds")))

sigma_cell_1 <- read_matrix("Sigma_cell_fold1")
sigma_cell_2 <- read_matrix("Sigma_cell_fold2")
sigma_de_1 <- read_matrix("Sigma_DE_fold1")
sigma_de_2 <- read_matrix("Sigma_DE_fold2")

lambda <- c(
  cell_fold1 = as.numeric(attr(sigma_cell_1, "lambda")),
  cell_fold2 = as.numeric(attr(sigma_cell_2, "lambda")),
  de_fold1 = as.numeric(attr(sigma_de_1, "lambda")),
  de_fold2 = as.numeric(attr(sigma_de_2, "lambda"))
)

sigma_cell <- plain_matrix((unshrink(sigma_cell_1) + unshrink(sigma_cell_2)) / 2)
sigma_de <- plain_matrix((unshrink(sigma_de_1) + unshrink(sigma_de_2)) / 2)
genes <- rownames(sigma_cell)
if (!identical(dimnames(sigma_cell), dimnames(sigma_de))) stop("Gene dimensions differ")

k <- 50L
eig_cell <- RSpectra::eigs_sym(sigma_cell, k = k, which = "LA")
eig_de <- RSpectra::eigs_sym(sigma_de, k = k, which = "LA")
write.csv(
  data.frame(
    component = rep(seq_len(k), 2L),
    matrix = rep(c("Sigma_cell unshrunk", "Sigma_DE unshrunk"), each = k),
    eigenvalue = c(eig_cell$values, eig_de$values)
  ),
  file.path(paths$root, "eigenvalues_unshrunk.csv"),
  row.names = FALSE
)

lower <- lower.tri(sigma_cell)
x <- sigma_cell[lower]
y <- sigma_de[lower]
comparison <- data.frame(
  pearson_offdiag = stats::cor(x, y),
  spearman_offdiag = stats::cor(x, y, method = "spearman"),
  mae_offdiag = mean(abs(x - y)),
  rmse_offdiag = sqrt(mean((x - y)^2)),
  top50_eigenvalue_correlation = stats::cor(eig_cell$values, eig_de$values),
  top_eigenvalue_cell = eig_cell$values[1],
  top_eigenvalue_de = eig_de$values[1],
  top_eigenvalue_ratio_de_to_cell = eig_de$values[1] / eig_cell$values[1],
  shrinkage_lambda_cell = mean(lambda[c("cell_fold1", "cell_fold2")]),
  shrinkage_lambda_de = mean(lambda[c("de_fold1", "de_fold2")])
)
write.csv(comparison, file.path(paths$root, "matrix_comparison_unshrunk.csv"), row.names = FALSE)

important_genes <- read.csv(file.path(paths$root, "heatmap_genes.csv"), stringsAsFactors = FALSE)$gene
important <- match(important_genes, genes)
if (anyNA(important)) stop("Heatmap genes do not match covariance matrices")

set.seed(20260908L)
lower_indices <- which(lower, arr.ind = TRUE)
sample_size <- min(100000L, nrow(lower_indices))
sampled <- lower_indices[sample(seq_len(nrow(lower_indices)), sample_size), , drop = FALSE]
scatter_cell <- sigma_cell[sampled]
scatter_de <- sigma_de[sampled]

plot_diagnostics <- function(device_file, device = c("pdf", "png")) {
  device <- match.arg(device)
  if (device == "pdf") grDevices::pdf(device_file, width = 12, height = 10)
  else grDevices::png(device_file, width = 2400, height = 2000, res = 200)
  on.exit(grDevices::dev.off(), add = TRUE)

  layout(matrix(seq_len(4L), nrow = 2L, byrow = TRUE))
  panel_label <- function(label) {
    mtext(label, side = 3, line = 1.1, adj = 0, font = 2, cex = 1.25)
  }

  common_margins <- c(6.5, 6.5, 3.5, 1)
  par(mar = common_margins)
  eigenvalue_limit <- 1.05 * max(c(eig_cell$values, eig_de$values))
  plot(seq_len(k), eig_cell$values, type = "b", pch = 16, col = "#2166AC",
       ylim = c(0, eigenvalue_limit), xlab = "Component", ylab = "Eigenvalue",
       main = "Leading eigenvalues (no shrinkage)")
  lines(seq_len(k), eig_de$values, type = "b", pch = 16, col = "#B2182B")
  legend("topright", c(expression(Sigma[cell]), expression(Sigma[DE])),
         col = c("#2166AC", "#B2182B"), pch = 16, lty = 1, bty = "n", cex = 1.2)
  panel_label("A")

  plot(scatter_cell, scatter_de, pch = 16, cex = 0.25,
       col = grDevices::adjustcolor("black", 0.12),
       xlim = c(-0.3, 0.3), ylim = c(-0.3, 0.3),
       xlab = expression(Sigma[cell]~"off-diagonal"),
       ylab = expression(Sigma[DE]~"off-diagonal"),
       main = sprintf("100,000 gene pairs (Pearson r = %.3f)", comparison$pearson_offdiag))
  abline(0, 1, col = "#B2182B", lwd = 2)
  panel_label("B")

  cell_subset <- sigma_cell[important, important, drop = FALSE]
  de_subset <- sigma_de[important, important, drop = FALSE]
  offdiag_values <- c(cell_subset[lower.tri(cell_subset)], de_subset[lower.tri(de_subset)])
  limit <- max(abs(offdiag_values))
  palette <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)

  draw_heatmap <- function(values, title, label) {
    par(mar = common_margins)
    image(seq_along(important), seq_along(important), t(values[nrow(values):1, ]),
          col = palette, zlim = c(-limit, limit), axes = FALSE,
          xlab = "", ylab = "", main = title)
    axis(1, at = seq_along(important), labels = genes[important], las = 2, cex.axis = 0.55)
    axis(2, at = seq_along(important), labels = rev(genes[important]), las = 2, cex.axis = 0.55)
    panel_label(label)
  }
  draw_heatmap(cell_subset, expression(Sigma[cell]~"(no shrinkage)"), "C")
  draw_heatmap(de_subset, expression(Sigma[DE]~"(no shrinkage)"), "D")
}

plot_diagnostics(file.path(paths$root, "covariance_comparison_unshrunk.pdf"), "pdf")
plot_diagnostics(file.path(paths$root, "covariance_comparison_unshrunk.png"), "png")
message("Saved unshrunk comparison under ", paths$root)
