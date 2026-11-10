#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: worker.R <chunk-task> <asset-dir> <output-dir>")
}

chunk_task <- as.integer(args[[1L]])
asset_dir <- normalizePath(args[[2L]], mustWork = TRUE)
output_dir <- args[[3L]]

if (is.na(chunk_task) || chunk_task < 1L) {
  stop("chunk-task must be a positive integer.")
}

suppressPackageStartupMessages(library(susieR))

chunk_manifest <- readRDS(file.path(asset_dir, "chunk_manifest.rds"))
if (chunk_task > nrow(chunk_manifest)) {
  stop("chunk-task exceeds the chunk manifest.")
}
chunk <- chunk_manifest[chunk_task, , drop = FALSE]
compute_standard_susie <- file.exists(
  file.path(asset_dir, "compute_standard_susie.flag")
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, sprintf("result_chunk_%04d.rds", chunk_task))
if (file.exists(output_path)) {
  previous <- tryCatch(readRDS(output_path), error = function(e) NULL)
  if (!is.null(previous) &&
      identical(previous$chunk_task, chunk_task) &&
      nrow(previous$results) == chunk$n_cells[[1L]] &&
      all(is.finite(previous$results$max_pip_susieLMM)) &&
      (!compute_standard_susie ||
       ("max_pip_susie" %in% names(previous$results) &&
        all(is.finite(previous$results$max_pip_susie))))) {
    cat("Validated chunk result already exists; skipping", output_path, "\n")
    quit(save = "no", status = 0L)
  }
}

fold_id <- chunk$fold[[1L]]
asset_path <- file.path(asset_dir, sprintf("rotated_fold_%02d.rds", fold_id))
cat("Loading rotated fold asset", asset_path, "\n")
asset <- readRDS(asset_path)
if (!identical(asset$fold, fold_id)) {
  stop("Rotated asset has the wrong fold.")
}

X_tilde <- asset$X_tilde
X_tilde_sq <- X_tilde^2
lambda <- asset$lambda
n <- nrow(X_tilde)
if (compute_standard_susie) {
  if (is.null(asset$Y_raw)) {
    stop("Standard SuSiE was requested but raw held-out responses are absent.")
  }
  X_raw <- readRDS(file.path(asset_dir, "selected_X.rds"))
  if (!identical(dim(X_raw), dim(X_tilde))) {
    stop("The raw and rotated design matrices have different dimensions.")
  }
}

susie_init_arg <- function(init) {
  if (is.null(init)) {
    return(list())
  }
  if ("model_init" %in% names(formals(susieR::susie))) {
    return(list(model_init = init))
  }
  list(s_init = init)
}

neg_loglik_delta <- function(delta, lambda, et_sq, tau, n) {
  if (delta < 0) {
    return(Inf)
  }
  d_scaled <- 1 + delta * lambda
  sig2_hat <- sum((et_sq + tau) / d_scaled) / n
  if (sig2_hat <= 0) {
    return(Inf)
  }
  n * log(sig2_hat) + sum(log(d_scaled))
}

fit_rotated <- function(y_tilde, y_variance, L = 20L, tol = 1e-4,
                        max_outer_iter = 100L, inner_max_iter = 1L,
                        final_max_iter = 100L) {
  delta <- 0
  sigma2 <- as.numeric(y_variance) / 2
  sigma_g2 <- 0
  s_fit <- NULL
  outer_converged <- FALSE

  for (iter in seq_len(max_outer_iter)) {
    d <- sigma2 * (1 + delta * lambda)
    w <- 1 / sqrt(d)
    y_star <- y_tilde * w
    X_star <- X_tilde * w

    s_fit <- suppressMessages(suppressWarnings(do.call(susieR::susie, c(
      list(
        X = X_star,
        y = y_star,
        L = L,
        estimate_residual_variance = FALSE,
        residual_variance = 1,
        estimate_prior_variance = TRUE,
        max_iter = inner_max_iter,
        intercept = FALSE,
        standardize = FALSE
      ),
      susie_init_arg(s_fit)
    ))))

    beta_hat <- coef(s_fit)[-1L]
    e_tilde <- as.vector(y_tilde) - as.vector(X_tilde %*% beta_hat)
    et_sq <- e_tilde^2

    bbar_by_effect <- s_fit$alpha * s_fit$mu
    second_moment_sum <- colSums(s_fit$alpha * s_fit$mu2)
    fitted_by_effect <- X_tilde %*% t(bbar_by_effect)
    tau <- as.vector(X_tilde_sq %*% second_moment_sum) -
      rowSums(fitted_by_effect^2)
    tau <- pmax(tau, 0)

    opt_res <- optimize(
      neg_loglik_delta,
      interval = c(0, 1000000),
      lambda = lambda,
      et_sq = et_sq,
      tau = tau,
      n = n
    )
    delta_new <- opt_res$minimum
    d_scaled <- 1 + delta_new * lambda
    sigma2_new <- max(sum((et_sq + tau) / d_scaled) / n, 1e-8)
    sigma_g2_new <- delta_new * sigma2_new

    rel_diff_s2 <- abs(sigma2_new - sigma2) / max(sigma2, 1e-8)
    rel_diff_sg2 <- abs(sigma_g2_new - sigma_g2) / max(sigma_g2, 1e-8)
    sigma2 <- sigma2_new
    sigma_g2 <- sigma_g2_new
    delta <- delta_new

    if (rel_diff_s2 < tol && rel_diff_sg2 < tol) {
      outer_converged <- TRUE
      break
    }
  }

  d <- sigma2 * (1 + delta * lambda)
  w <- 1 / sqrt(d)
  final_fit <- suppressMessages(suppressWarnings(do.call(susieR::susie, c(
    list(
      X = X_tilde * w,
      y = y_tilde * w,
      L = L,
      estimate_residual_variance = FALSE,
      residual_variance = 1,
      max_iter = final_max_iter,
      intercept = FALSE,
      standardize = FALSE
    ),
    susie_init_arg(s_fit)
  ))))

  list(
    max_pip = max(final_fit$pip),
    sigma2 = sigma2,
    sigma_g2 = sigma_g2,
    h2 = sigma_g2 / (sigma_g2 + sigma2),
    outer_iterations = iter,
    outer_converged = outer_converged,
    susie_converged = isTRUE(final_fit$converged)
  )
}

local_columns <- seq.int(chunk$local_start[[1L]], chunk$local_end[[1L]])
results <- vector("list", length(local_columns))
for (j in seq_along(local_columns)) {
  local_column <- local_columns[[j]]
  cat(sprintf(
    "Chunk %d, fold %d: fitting held-out cell %d/%d (%s)\n",
    chunk_task, fold_id, j, length(local_columns), asset$cell_name[[local_column]]
  ))
  fit <- fit_rotated(
    y_tilde = asset$Y_tilde[, local_column],
    y_variance = asset$y_variance[[local_column]]
  )
  max_pip_susie <- NA_real_
  standard_susie_converged <- NA
  if (compute_standard_susie) {
    standard_fit <- suppressMessages(suppressWarnings(susieR::susie(
      X = X_raw,
      y = asset$Y_raw[, local_column],
      L = 20L
    )))
    max_pip_susie <- max(standard_fit$pip)
    standard_susie_converged <- isTRUE(standard_fit$converged)
    rm(standard_fit)
  }
  results[[j]] <- data.frame(
    cell_index = asset$cell_index[[local_column]],
    cell_name = asset$cell_name[[local_column]],
    fold = fold_id,
    max_pip_susie = max_pip_susie,
    max_pip_susieLMM = fit$max_pip,
    sigma2 = fit$sigma2,
    sigma_g2 = fit$sigma_g2,
    h2 = fit$h2,
    outer_iterations = fit$outer_iterations,
    outer_converged = fit$outer_converged,
    susie_converged = fit$susie_converged,
    standard_susie_converged = standard_susie_converged,
    stringsAsFactors = FALSE
  )
  rm(fit)
  invisible(gc())
}
results <- do.call(rbind, results)

record <- list(
  chunk_task = chunk_task,
  fold = fold_id,
  results = results,
  susieLMM_version = as.character(utils::packageVersion("susieLMM")),
  susieR_version = as.character(utils::packageVersion("susieR")),
  completed_at = format(Sys.time(), tz = "UTC", usetz = TRUE)
)
temporary_path <- tempfile(
  pattern = "jost-crossfit-chunk-", tmpdir = output_dir, fileext = ".rds"
)
saveRDS(record, temporary_path)
if (!file.rename(temporary_path, output_path)) {
  stop("Failed to move the completed chunk result to ", output_path)
}
cat("Saved", output_path, "\n")
