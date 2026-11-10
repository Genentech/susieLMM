#!/usr/bin/env Rscript

# Complete SuSiE-ash results for Figure 4 replicates whose joint
# SuSiE-inf/SuSiE-ash worker stopped at a nonconverged SuSiE-inf fit.

suppressPackageStartupMessages({
  library(Matrix)
  library(susieR)
})

required_susieR_version <- "0.16.6"
susieR_version <- as.character(packageVersion("susieR"))
susieLMM_version <- as.character(packageVersion("susieLMM"))
if (!identical(susieR_version, required_susieR_version)) {
  stop(
    "Figure 4 requires susieR ", required_susieR_version,
    "; loaded ", susieR_version, "."
  )
}

args <- commandArgs(trailingOnly = TRUE)
rep_id <- if (length(args) >= 1L) suppressWarnings(as.integer(args[[1L]])) else 1L
out_dir <- if (length(args) >= 2L) args[[2L]] else "."
if (is.na(rep_id) || rep_id < 1L) {
  stop("REP_ID must be a positive integer.")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

p <- 1000L
k <- 10L
L_susie <- 20L
sigma_g2_values <- c(0.1, 1, 4, 10)
n_values <- c(100L, 500L, 1000L, 5000L, 10000L)
rho <- 0.1
block_props <- c(0.4, 0.3, 0.1, 0.1, 0.05, rep(0.01, 5))
susie_max_iter <- suppressWarnings(as.integer(
  Sys.getenv("FIGURE4_SUSIE_MAX_ITER", "5000")
))
if (is.na(susie_max_iter) || susie_max_iter < 1000L) {
  stop("FIGURE4_SUSIE_MAX_ITER must be an integer of at least 1000.")
}

get_base_block_weak <- function(n_sub, rho) {
  if (n_sub == 1L) {
    return(matrix(1, 1, 1))
  }
  block <- matrix(rho, n_sub, n_sub)
  diag(block) <- 1
  block
}

get_Sigma_weak <- function(block_sizes, rho) {
  as.matrix(Matrix::bdiag(lapply(
    block_sizes,
    function(size) get_base_block_weak(size, rho)
  )))
}

calc_cs_metrics <- function(fit, causal) {
  cs <- fit$sets$cs
  if (is.null(cs) || length(cs) == 0L) {
    return(c(pow = 0, fdr = 0))
  }
  cs_has_causal <- vapply(cs, function(indices) {
    any(indices %in% causal)
  }, logical(1))
  covered <- unique(unlist(cs, use.names = FALSE))
  c(
    pow = sum(causal %in% covered) / length(causal),
    fdr = sum(!cs_has_causal) / length(cs)
  )
}

run_fit <- function(fit_call) {
  warning_messages <- character()
  fit <- withCallingHandlers(
    fit_call(),
    warning = function(condition) {
      warning_messages <<- c(warning_messages, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = unique(warning_messages))
}

format_warnings <- function(warnings) {
  if (length(warnings) == 0L) NA_character_ else paste(warnings, collapse = " | ")
}

set.seed(rep_id)
results <- list()
result_index <- 0L

for (n in n_values) {
  current_block_sizes <- as.integer(n * block_props)
  if (sum(current_block_sizes) != n) {
    stop("Scaled block sizes do not sum to n = ", n)
  }
  Sigma <- get_Sigma_weak(current_block_sizes, rho)
  chol_factor <- t(chol(Sigma))

  X_indep <- matrix(rnorm(n * p), n, p)
  X <- as.matrix(chol_factor %*% X_indep)
  X <- scale(X)
  causal_idx <- sample(seq_len(p), k)
  beta <- numeric(p)
  beta[causal_idx] <- rnorm(k)
  sparse_signal <- as.vector(X %*% beta)
  g_unit <- as.vector(chol_factor %*% rnorm(n))
  epsilon_unit <- rnorm(n)
  rng_after_simulation <- .Random.seed

  for (sigma_g2 in sigma_g2_values) {
    y <- sparse_signal + sqrt(sigma_g2) * g_unit + epsilon_unit
    message(
      "Fitting SuSiE-ash for replicate ", rep_id,
      ", n = ", n, ", sigma_g2 = ", sigma_g2
    )
    ash <- run_fit(function() susieR::susie(
      X, y,
      L = L_susie,
      standardize = FALSE,
      unmappable_effects = "ash",
      slot_prior = susieR::slot_prior_betabinom(1, 1),
      max_iter = susie_max_iter,
      verbose = FALSE
    ))
    if (!isTRUE(ash$fit$converged)) {
      stop(
        "Nonconverged SuSiE-ash fit for replicate ", rep_id,
        ", n = ", n, ", sigma_g2 = ", sigma_g2
      )
    }
    ash_metrics <- calc_cs_metrics(ash$fit, causal_idx)

    result_index <- result_index + 1L
    results[[result_index]] <- data.frame(
      rep = rep_id,
      n = n,
      sigma_g2 = sigma_g2,
      rho = rho,
      block_sizes = paste(current_block_sizes, collapse = ";"),
      susieR_version = susieR_version,
      susieLMM_version = susieLMM_version,
      susie_max_iter = susie_max_iter,
      converged_ash = ash$fit$converged,
      pow_ash = unname(ash_metrics[["pow"]]),
      fdr_ash = unname(ash_metrics[["fdr"]]),
      warning_ash = format_warnings(ash$warnings),
      stringsAsFactors = FALSE
    )
    rm(ash)
  }

  .Random.seed <- rng_after_simulation
  rm(Sigma, chol_factor, X_indep, X, sparse_signal, g_unit, epsilon_unit)
  gc(verbose = FALSE)
}

result_file <- file.path(
  out_dir,
  paste0("rep_sim4_ash_completion_", rep_id, ".rds")
)
saveRDS(do.call(rbind, results), result_file)
message("Wrote ", normalizePath(result_file))
