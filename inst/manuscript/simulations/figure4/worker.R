stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
library(susieLMM)
library(susieR)
library(MASS)
library(Matrix) # Required for bdiag

required_susieR_version <- "0.16.6"
susieR_version <- as.character(packageVersion("susieR"))
susieLMM_version <- as.character(packageVersion("susieLMM"))
if (!identical(susieR_version, required_susieR_version)) {
  stop(
    "Figure 4 requires susieR ", required_susieR_version,
    "; loaded ", susieR_version, "."
  )
}

# Usage: Rscript worker.R [rep_id] [output_dir]
args <- commandArgs(trailingOnly = TRUE)
rep_id <- if (length(args) > 0) as.numeric(args[1]) else 1
out_dir <- if (length(args) > 1) args[2] else "."
set.seed(rep_id) # Unique seed for every job

# --- Parameters ---
p <- 1000; k <- 10
sigma_g2_values <- c(0.1, 1, 4, 10)
n_values <- c(100, 500, 1000, 5000, 10000)
rho <- 0.1 # Weak correlation to test the accumulation effect
susie_max_iter <- suppressWarnings(as.integer(
  Sys.getenv("FIGURE4_SUSIE_MAX_ITER", "5000")
))
if (is.na(susie_max_iter) || susie_max_iter < 1000L) {
  stop("FIGURE4_SUSIE_MAX_ITER must be an integer of at least 1000.")
}

# Proportions derived from your original block_sizes: 
# c(400, 300, 100, 100, 50, 10, 10, 10, 10, 10) / 1000
block_props <- c(0.4, 0.3, 0.1, 0.1, 0.05, 0.01, 0.01, 0.01, 0.01, 0.01)

# --- 1. Helper Functions ---

get_base_block_weak <- function(n_sub, rho) {
  if (n_sub == 1) return(matrix(1, 1, 1))
  Arch <- matrix(rho, n_sub, n_sub)
  diag(Arch) <- 1
  return(Arch)
}

get_Sigma_weak <- function(block_sizes, rho) {
  # Generate a base correlation block for each population size
  blocks <- lapply(block_sizes, function(s) get_base_block_weak(s, rho))
  
  # Assemble the global n x n Sigma matrix
  Sigma <- as.matrix(Matrix::bdiag(blocks))
  return(Sigma)
}

calc_cs_metrics <- function(fit, causal) {
  cs <- fit$sets$cs
  if (is.null(cs) || length(cs) == 0) {
    return(c(pow = 0, fdr = 0))
  }

  cs_has_causal <- vapply(cs, function(x) any(x %in% causal), logical(1))
  covered_causal <- unique(unlist(cs, use.names = FALSE))

  pow <- if(length(causal) > 0) sum(causal %in% covered_causal) / length(causal) else 0
  fdr <- sum(!cs_has_causal) / length(cs)
  return(c(pow = pow, fdr = fdr))
}

# --- Execution ---
results <- list()

for (n in n_values) {
  
  # Scale block sizes to current n
  current_block_sizes <- as.integer(n * block_props)
  if (sum(current_block_sizes) != n) {
    stop("Scaled block sizes do not sum to n = ", n)
  }
  Sigma <- get_Sigma_weak(current_block_sizes, rho)
  
  # 1. Get the lower triangular Cholesky factor of Sigma
  # (Since Sigma is a valid correlation matrix, chol() will work)
  L <- t(chol(Sigma))

  # Generate one paired data set for this replicate and sample size. Across
  # sigma_g2 values, only the scale of the same structured draw changes.
  X_indep <- matrix(rnorm(n * p), n, p)
  X <- as.matrix(L %*% X_indep)
  X <- scale(X)

  causal_idx <- sample(1:p, k)
  beta <- rep(0, p)
  beta[causal_idx] <- rnorm(k)
  sparse_signal <- as.vector(X %*% beta)
  g_unit <- as.vector(L %*% rnorm(n))
  epsilon_unit <- rnorm(n)
  
  # Estimate gene covariance across reference profiles once per (replicate, n).
  # Keep the true Sigma above only for data generation.
  S <- corpcor::cov.shrink(t(X), verbose = FALSE)
  Sigma_est <- S / mean(diag(S))
  stopifnot(all(is.finite(Sigma_est)),
            abs(mean(diag(Sigma_est)) - 1) < 1e-12)

  for (sg2 in sigma_g2_values) {
    y <- sparse_signal + sqrt(sg2) * g_unit + epsilon_unit

    message("Fitting replicate ", rep_id, ", n = ", n, ", sigma_g2 = ", sg2)
    
    # 3. Fit Models
    fit_lmm <- susieLMM(
      X, y, Sigma_est,
      L = 20,
      standardize = FALSE,
      final_max_iter = susie_max_iter,
      diagnostics = FALSE,
      verbose = FALSE
    )$model
    fit_std <- susie(
      X, y,
      L = 20,
      standardize = FALSE,
      max_iter = susie_max_iter,
      verbose = FALSE
    )
    if (!isTRUE(fit_lmm$converged) || !isTRUE(fit_std$converged)) {
      stop(
        "Nonconverged fit for replicate ", rep_id,
        ", n = ", n, ", sigma_g2 = ", sg2,
        ": susieLMM = ", isTRUE(fit_lmm$converged),
        ", SuSiE = ", isTRUE(fit_std$converged)
      )
    }

    # 4. Calculate metrics from 95% credible sets
    m_lmm <- calc_cs_metrics(fit_lmm, causal_idx)
    m_std <- calc_cs_metrics(fit_std, causal_idx)
    
    results[[paste(n, sg2)]] <- data.frame(
      rep = rep_id, n = n, sigma_g2 = sg2, rho = rho,
      block_sizes = paste(current_block_sizes, collapse = ";"),
      susieR_version = susieR_version,
      susieLMM_version = susieLMM_version,
      susie_max_iter = susie_max_iter,
      covariance_estimator = "corpcor::cov.shrink(t(X))/mean(diag(S))",
      converged_lmm = fit_lmm$converged,
      converged_std = fit_std$converged,
      pow_lmm = m_lmm[1], fdr_lmm = m_lmm[2], 
      pow_std = m_std[1], fdr_std = m_std[2]
    )
  }
}

# Save results to the specified directory
saveRDS(do.call(rbind, results), file = file.path(out_dir, paste0("rep_sim4_", rep_id, ".rds")))
