#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: positive_worker.R <chunk-task> <asset-dir> <output-dir>")
}

chunk_task <- as.integer(args[[1L]])
asset_dir <- normalizePath(args[[2L]], mustWork = TRUE)
output_dir <- args[[3L]]
if (is.na(chunk_task) || chunk_task < 1L) {
  stop("chunk-task must be a positive integer.")
}

suppressPackageStartupMessages(library(susieR))

manifest <- readRDS(file.path(asset_dir, "positive_chunk_manifest.rds"))
if (chunk_task > nrow(manifest)) {
  stop("chunk-task exceeds the positive-control manifest.")
}
chunk <- manifest[chunk_task, , drop = FALSE]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(
  output_dir, sprintf("positive_result_chunk_%04d.rds", chunk_task)
)
if (file.exists(output_path)) {
  previous <- tryCatch(readRDS(output_path), error = function(e) NULL)
  if (!is.null(previous) &&
      identical(previous$chunk_task, chunk_task) &&
      nrow(previous$results) == chunk$n_cells[[1L]] &&
      all(is.finite(previous$results$rank_susie)) &&
      all(is.finite(previous$results$rank_susieLMM))) {
    cat("Validated positive-control result already exists; skipping",
        output_path, "\n")
    quit(save = "no", status = 0L)
  }
}

model_asset <- readRDS(file.path(asset_dir, "positive_model_asset.rds"))
chunk_asset <- readRDS(
  file.path(asset_dir, sprintf("positive_chunk_%04d.rds", chunk_task))
)
if (!identical(chunk_asset$chunk_task, chunk_task)) {
  stop("Positive-control asset has the wrong chunk identifier.")
}

X_raw <- readRDS(file.path(asset_dir, "selected_X.rds"))
X_tilde <- model_asset$X_tilde
X_tilde_sq <- X_tilde^2
lambda <- model_asset$lambda
perturbation_names <- model_asset$perturbation_names
n <- nrow(X_tilde)
if (!identical(dim(X_raw), dim(X_tilde)) ||
    !identical(colnames(X_raw), perturbation_names)) {
  stop("The raw and rotated positive-control designs do not align.")
}

susie_init_arg <- function(init) {
  if (is.null(init)) return(list())
  if ("model_init" %in% names(formals(susieR::susie))) {
    return(list(model_init = init))
  }
  list(s_init = init)
}

neg_loglik_delta <- function(delta, lambda, et_sq, tau, n) {
  if (delta < 0) return(Inf)
  d_scaled <- 1 + delta * lambda
  sig2_hat <- sum((et_sq + tau) / d_scaled) / n
  if (sig2_hat <= 0) return(Inf)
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
    pip = final_fit$pip,
    sigma2 = sigma2,
    sigma_g2 = sigma_g2,
    h2 = sigma_g2 / (sigma_g2 + sigma2),
    outer_iterations = iter,
    outer_converged = outer_converged,
    susie_converged = isTRUE(final_fit$converged)
  )
}

rank_target <- function(pip, target) {
  rank <- match(target, perturbation_names[order(pip, decreasing = TRUE)])
  if (is.na(rank)) stop("Target is absent from the perturbation dictionary: ", target)
  rank
}

results <- vector("list", chunk$n_cells[[1L]])
for (j in seq_len(chunk$n_cells[[1L]])) {
  cat(sprintf(
    "Positive chunk %d: fitting cell %d/%d (%s)\n",
    chunk_task, j, chunk$n_cells[[1L]], chunk_asset$cell_name[[j]]
  ))
  standard_fit <- suppressMessages(suppressWarnings(susieR::susie(
    X = X_raw,
    y = chunk_asset$Y_raw[, j],
    L = 20L
  )))
  lmm_fit <- fit_rotated(
    y_tilde = chunk_asset$Y_tilde[, j],
    y_variance = chunk_asset$y_variance[[j]]
  )
  target <- chunk_asset$true_gene[[j]]
  results[[j]] <- data.frame(
    cell_index = chunk_asset$cell_index[[j]],
    cell_name = chunk_asset$cell_name[[j]],
    true_gene = target,
    rank_susie = rank_target(standard_fit$pip, target),
    rank_susieLMM = rank_target(lmm_fit$pip, target),
    sigma2 = lmm_fit$sigma2,
    sigma_g2 = lmm_fit$sigma_g2,
    h2 = lmm_fit$h2,
    outer_iterations = lmm_fit$outer_iterations,
    outer_converged = lmm_fit$outer_converged,
    susie_converged = lmm_fit$susie_converged,
    standard_susie_converged = isTRUE(standard_fit$converged),
    stringsAsFactors = FALSE
  )
  rm(standard_fit, lmm_fit)
  invisible(gc())
}

record <- list(
  chunk_task = chunk_task,
  results = do.call(rbind, results),
  susieLMM_version = as.character(utils::packageVersion("susieLMM")),
  susieR_version = as.character(utils::packageVersion("susieR")),
  completed_at = format(Sys.time(), tz = "UTC", usetz = TRUE)
)
temporary_path <- tempfile(
  pattern = "jost-positive-chunk-", tmpdir = output_dir, fileext = ".rds"
)
saveRDS(record, temporary_path)
if (!file.rename(temporary_path, output_path)) {
  stop("Failed to move the completed positive-control result to ", output_path)
}
cat("Saved", output_path, "\n")
