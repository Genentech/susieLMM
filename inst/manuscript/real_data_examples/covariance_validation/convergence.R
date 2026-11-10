#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(corpcor))
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

plain_matrix <- function(x) {
  class(x) <- c("matrix", "array")
  x
}

paths <- analysis_paths()
total_reps <- env_integer("SIGMA_TOTAL_REPS", 5000L)
reps_per_task <- env_integer("SIGMA_REPS_PER_TASK", 5L)
if (total_reps %% 2L != 0L) stop("SIGMA_TOTAL_REPS must be even")
reps_per_pool <- total_reps %/% 2L
chunks_per_pool <- ceiling(reps_per_pool / reps_per_task)

read_pool <- function(pool) {
  files <- file.path(paths$chunks, sprintf("de_pool%d_chunk%03d.rds", pool, seq_len(chunks_per_pool)))
  if (any(!file.exists(files))) stop("Missing DE chunks for pool ", pool)
  z <- do.call(cbind, lapply(files, function(path) readRDS(path)$z))
  if (ncol(z) != reps_per_pool) stop("Unexpected repetition count for pool ", pool)
  z
}

message("Reading ", total_reps, " DE contrasts")
z1 <- read_pool(1L)
z2 <- read_pool(2L)
sigma_cell <- plain_matrix(readRDS(file.path(paths$root, "Sigma_cell.rds")))
sigma_cell_1 <- plain_matrix(readRDS(file.path(paths$root, "Sigma_cell_fold1.rds")))
sigma_cell_2 <- plain_matrix(readRDS(file.path(paths$root, "Sigma_cell_fold2.rds")))
if (!identical(rownames(z1), rownames(sigma_cell)) || !identical(rownames(z2), rownames(sigma_cell))) {
  stop("Gene order differs between DE and cell matrices")
}

off_diagonal <- function(x) x[lower.tri(x)]
r_cell_split <- stats::cor(off_diagonal(sigma_cell_1), off_diagonal(sigma_cell_2))

requested <- c(100L, 250L, 500L, 1000L, 2000L, 5000L)
requested <- requested[requested <= total_reps & requested %% 2L == 0L]
results <- vector("list", length(requested))

for (j in seq_along(requested)) {
  n_total <- requested[j]
  n_pool <- n_total %/% 2L
  message("Estimating convergence point at ", n_total, " total contrasts")
  de1 <- corpcor::cor.shrink(t(z1[, seq_len(n_pool), drop = FALSE]), verbose = FALSE)
  de2 <- corpcor::cor.shrink(t(z2[, seq_len(n_pool), drop = FALSE]), verbose = FALSE)
  lambda1 <- as.numeric(attr(de1, "lambda"))
  lambda2 <- as.numeric(attr(de2, "lambda"))
  de1 <- plain_matrix(de1)
  de2 <- plain_matrix(de2)
  de <- plain_matrix((de1 + de2) / 2)
  r_de_split <- stats::cor(off_diagonal(de1), off_diagonal(de2))
  r_final <- stats::cor(off_diagonal(sigma_cell), off_diagonal(de))
  r_cross_12 <- stats::cor(off_diagonal(sigma_cell_1), off_diagonal(de2))
  r_cross_21 <- stats::cor(off_diagonal(sigma_cell_2), off_diagonal(de1))
  noise_ceiling <- sqrt(r_cell_split * r_de_split)
  results[[j]] <- data.frame(
    total_replicates = n_total,
    replicates_per_fold = n_pool,
    pearson_cell_vs_de = r_final,
    pearson_de_fold_reliability = r_de_split,
    mean_independent_crossfit_correlation = mean(c(r_cross_12, r_cross_21)),
    independent_crossfit_noise_ceiling = noise_ceiling,
    crossfit_fraction_of_noise_ceiling = mean(c(r_cross_12, r_cross_21)) / noise_ceiling,
    shrinkage_lambda_de_fold1 = lambda1,
    shrinkage_lambda_de_fold2 = lambda2
  )
  rm(de1, de2, de)
  gc()
}

results <- do.call(rbind, results)
write.csv(results, file.path(paths$root, "replicate_convergence.csv"), row.names = FALSE)

grDevices::pdf(file.path(paths$root, "replicate_convergence.pdf"), width = 6.5, height = 5)
par(mar = c(4.5, 4.5, 1.5, 1))
plot(results$total_replicates, results$pearson_cell_vs_de, type = "b", pch = 16,
     log = "x", xaxt = "n", ylim = c(0, 1), xlab = "Number of pseudo-DE contrasts",
     ylab = expression(Pearson~correlation~with~hat(Sigma)[cell]))
axis(1, at = results$total_replicates, labels = results$total_replicates)
lines(results$total_replicates, results$mean_independent_crossfit_correlation,
      type = "b", pch = 17, col = "#B2182B")
lines(results$total_replicates, results$independent_crossfit_noise_ceiling,
      type = "b", pch = 1, lty = 2, col = "#2166AC")
legend("bottomright",
       c("Final averaged matrices", "Independent cross-fit", "Cross-fit noise ceiling"),
       col = c("black", "#B2182B", "#2166AC"), pch = c(16, 17, 1),
       lty = c(1, 1, 2), bty = "n")
grDevices::dev.off()

grDevices::png(file.path(paths$root, "replicate_convergence.png"), width = 1300, height = 1000, res = 200)
par(mar = c(4.5, 4.5, 1.5, 1))
plot(results$total_replicates, results$pearson_cell_vs_de, type = "b", pch = 16,
     log = "x", xaxt = "n", ylim = c(0, 1), xlab = "Number of pseudo-DE contrasts",
     ylab = expression(Pearson~correlation~with~hat(Sigma)[cell]))
axis(1, at = results$total_replicates, labels = results$total_replicates)
lines(results$total_replicates, results$mean_independent_crossfit_correlation,
      type = "b", pch = 17, col = "#B2182B")
lines(results$total_replicates, results$independent_crossfit_noise_ceiling,
      type = "b", pch = 1, lty = 2, col = "#2166AC")
legend("bottomright",
       c("Final averaged matrices", "Independent cross-fit", "Cross-fit noise ceiling"),
       col = c("black", "#B2182B", "#2166AC"), pch = c(16, 17, 1),
       lty = c(1, 1, 2), bty = "n")
grDevices::dev.off()
message("Saved replicate-count convergence summaries under ", paths$root)
