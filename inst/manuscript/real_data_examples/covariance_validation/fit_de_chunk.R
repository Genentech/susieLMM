#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(glmGamPoi))
source("inst/manuscript/real_data_examples/covariance_validation/common.R")

paths <- analysis_paths()
task_id <- env_integer("SLURM_ARRAY_TASK_ID", 1L)
total_reps <- env_integer("SIGMA_TOTAL_REPS", 1000L)
reps_per_task <- env_integer("SIGMA_REPS_PER_TASK", 5L)
if (total_reps %% 2L != 0L) stop("SIGMA_TOTAL_REPS must be even")
reps_per_pool <- total_reps %/% 2L
pool <- if (task_id %% 2L == 1L) 1L else 2L
chunk <- (task_id + 1L) %/% 2L
first_rep <- (chunk - 1L) * reps_per_task + 1L
last_rep <- min(chunk * reps_per_task, reps_per_pool)
if (first_rep > reps_per_pool) stop("Array task exceeds the requested number of repetitions")
rep_ids <- seq.int(first_rep, last_rep)

prepared <- readRDS(paths$prepared)
indices <- which(prepared$cell_data$crossfit_fold == pool)
counts <- prepared$counts[, indices, drop = FALSE]
cell_data <- prepared$cell_data[indices, , drop = FALSE]
size_factors <- prepared$size_factors[indices]
z_scores <- matrix(NA_real_, nrow = nrow(counts), ncol = length(rep_ids),
                   dimnames = list(rownames(counts), sprintf("pool%d_rep%04d", pool, rep_ids)))
diagnostics <- vector("list", length(rep_ids))

for (j in seq_along(rep_ids)) {
  rep_id <- rep_ids[j]
  seed <- 1000000L + 10000L * pool + rep_id
  cell_data$pseudo_treatment <- balanced_labels(cell_data$Run_ID, seed = seed)
  design <- full_rank_model_matrix(~ batch + plate + pseudo_treatment, cell_data)
  contrast <- grep("^pseudo_treatment", colnames(design), value = TRUE)
  if (length(contrast) != 1L) stop("Could not identify the pseudo-treatment coefficient")

  message("Pool ", pool, ", repetition ", rep_id, ": fitting ", nrow(counts),
          " genes x ", ncol(counts), " cells")
  started <- proc.time()[["elapsed"]]
  fit <- glmGamPoi::glm_gp(
    counts,
    design = design,
    size_factors = size_factors,
    overdispersion = TRUE,
    overdispersion_shrinkage = TRUE,
    verbose = FALSE
  )

  identity_design <- diag(nrow = ncol(fit$Beta))
  colnames(identity_design) <- colnames(fit$Beta)
  rownames(identity_design) <- colnames(fit$Beta)
  prediction <- stats::predict(fit, se.fit = TRUE, newdata = identity_design)
  coefficient <- fit$Beta[, contrast]
  standard_error <- prediction$se.fit[rownames(fit$Beta), contrast]
  z <- coefficient / standard_error
  if (any(!is.finite(z))) stop(sum(!is.finite(z)), " non-finite DE Z-scores in pool ", pool,
                              ", repetition ", rep_id)
  z_scores[, j] <- z[rownames(counts)]
  diagnostics[[j]] <- data.frame(
    pool = pool,
    repetition = rep_id,
    seed = seed,
    n_cells = ncol(counts),
    n_treated = sum(cell_data$pseudo_treatment),
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    mean_z = mean(z),
    sd_z = stats::sd(z),
    max_abs_z = max(abs(z))
  )
  rm(fit, prediction, coefficient, standard_error, z)
  gc()
}

result <- list(
  task_id = task_id,
  pool = pool,
  repetitions = rep_ids,
  z = z_scores,
  diagnostics = do.call(rbind, diagnostics)
)
saveRDS(result, file.path(paths$chunks, sprintf("de_pool%d_chunk%03d.rds", pool, chunk)))
message("Finished task ", task_id)
