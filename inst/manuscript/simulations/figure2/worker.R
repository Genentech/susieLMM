#!/usr/bin/env Rscript

# One replicate of the Figure 2 benchmark.
# Usage: Rscript worker.R REP_ID [OUTPUT_DIR]

suppressPackageStartupMessages({
  library(Matrix)
  library(susieR)
})

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
repo_root <- normalizePath(file.path(dirname(script_file), "..", "..", "..", ".."))
if (!file.exists(file.path(repo_root, "DESCRIPTION"))) {
  stop("Could not locate the susieLMM package root.")
}
source_version <- as.character(
  read.dcf(file.path(repo_root, "DESCRIPTION"))[, "Version"]
)
suppressPackageStartupMessages(library(susieLMM))
installed_version <- as.character(utils::packageVersion("susieLMM"))
if (!identical(installed_version, source_version)) {
  stop(
    "Installed susieLMM version ", installed_version,
    " does not match source version ", source_version, "."
  )
}

args <- commandArgs(trailingOnly = TRUE)
rep_id <- if (length(args) >= 1L) suppressWarnings(as.integer(args[[1L]])) else 1L
out_dir <- if (length(args) >= 2L) args[[2L]] else "."
if (is.na(rep_id) || rep_id < 1L) {
  stop("REP_ID must be a positive integer.")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

parse_numeric_grid <- function(value, label) {
  parsed <- suppressWarnings(as.numeric(strsplit(value, ",", fixed = TRUE)[[1L]]))
  if (length(parsed) == 0L || anyNA(parsed) || any(parsed < 0)) {
    stop(label, " must be a comma-separated list of non-negative numbers.")
  }
  unique(parsed)
}

parse_positive_integer <- function(value, label) {
  parsed <- suppressWarnings(as.integer(value))
  if (length(parsed) != 1L || is.na(parsed) || parsed < 1L) {
    stop(label, " must be a positive integer.")
  }
  parsed
}

parse_nonnegative_number <- function(value, label) {
  parsed <- suppressWarnings(as.numeric(value))
  if (length(parsed) != 1L || is.na(parsed) || !is.finite(parsed) || parsed < 0) {
    stop(label, " must be a finite non-negative number.")
  }
  parsed
}

n <- 1000L
p <- 1000L
n_causal <- 10L
n_blocks <- 100L
block_size <- 10L
rho <- 0.7
sigma_e2 <- 1
sigma_g2_values <- parse_numeric_grid(
  Sys.getenv("FIGURE2_SIGMA_GRID", "0.1,1,4,10"),
  "FIGURE2_SIGMA_GRID"
)
all_architectures <- c("Identity", "Block", "ER", "AR1")
architectures <- trimws(strsplit(
  Sys.getenv("FIGURE2_ARCHITECTURES", paste(all_architectures, collapse = ",")),
  ",",
  fixed = TRUE
)[[1L]])
if (length(architectures) == 0L || any(!architectures %in% all_architectures)) {
  stop("FIGURE2_ARCHITECTURES must contain only: ", paste(all_architectures, collapse = ", "))
}
all_method_keys <- c("susie", "inf", "ash", "lmm")
method_keys <- unique(trimws(strsplit(
  Sys.getenv("FIGURE2_METHODS", paste(all_method_keys, collapse = ",")),
  ",",
  fixed = TRUE
)[[1L]]))
if (length(method_keys) == 0L || any(!method_keys %in% all_method_keys)) {
  stop("FIGURE2_METHODS must contain only: ", paste(all_method_keys, collapse = ", "))
}
n_effects <- 20L
inner_max_iter <- parse_positive_integer(
  Sys.getenv("FIGURE2_INNER_MAX_ITER", "1"),
  "FIGURE2_INNER_MAX_ITER"
)
susie_max_iter <- parse_positive_integer(
  Sys.getenv("FIGURE2_SUSIE_MAX_ITER", "1000"),
  "FIGURE2_SUSIE_MAX_ITER"
)
beta_mode <- Sys.getenv("FIGURE2_BETA_MODE", "normal")
if (!beta_mode %in% c("bounded", "normal")) {
  stop("FIGURE2_BETA_MODE must be either 'bounded' or 'normal'.")
}
beta_sd <- suppressWarnings(as.numeric(Sys.getenv("FIGURE2_BETA_SD", "1")))
if (length(beta_sd) != 1L || is.na(beta_sd) || beta_sd <= 0) {
  stop("FIGURE2_BETA_SD must be a positive number.")
}
er_min_eigenvalue <- parse_nonnegative_number(
  Sys.getenv("FIGURE2_ER_MIN_EIGENVALUE", "0.01"),
  "FIGURE2_ER_MIN_EIGENVALUE"
)

if (n_blocks * block_size != n) {
  stop("n_blocks * block_size must equal n.")
}

make_base_block <- function(type, size) {
  if (type == "Identity") {
    return(diag(size))
  }
  if (type == "Block") {
    block <- matrix(rho, size, size)
    diag(block) <- 1
    return(block)
  }
  if (type == "ER") {
    block <- matrix(0, size, size)
    edge <- which(upper.tri(block), arr.ind = TRUE)
    present <- rbinom(nrow(edge), size = 1, prob = 0.9) == 1
    # Give each node a sign and derive edge signs from the node pair. This
    # retains positive and negative correlations but creates a coherent
    # within-program direction; independent edge signs cancel that direction
    # and make ten-gene ER blocks behave almost like Identity after the
    # positive-definite shift and correlation rescaling below.
    node_sign <- sample(c(-1, 1), size, replace = TRUE)
    weights <- runif(nrow(edge), 0.3, 0.9) *
      node_sign[edge[, 1L]] * node_sign[edge[, 2L]]
    block[edge[present, , drop = FALSE]] <- weights[present]
    block <- block + t(block)
    diag(block) <- 1
    lambda_min <- min(eigen(block, symmetric = TRUE, only.values = TRUE)$values)
    block <- block + max(0, er_min_eigenvalue - lambda_min) * diag(size)
    return(cov2cor(block))
  }
  if (type == "AR1") {
    adjacent_rho <- rbeta(size - 1L, 3, 1)
    block <- diag(size)
    for (i in 2:size) {
      for (j in seq_len(i - 1L)) {
        block[i, j] <- block[j, i] <- prod(adjacent_rho[j:(i - 1L)])
      }
    }
    return(block)
  }
  stop("Unknown covariance architecture: ", type)
}

transform_independent_rows <- function(white, blocks) {
  transformed <- white
  first <- 1L
  for (block in blocks) {
    last <- first + nrow(block) - 1L
    index <- first:last
    transformed[index, ] <- t(chol(block)) %*% white[index, , drop = FALSE]
    first <- last + 1L
  }
  transformed
}

draw_beta <- function(causal) {
  beta <- numeric(p)
  if (beta_mode == "normal") {
    beta[causal] <- rnorm(length(causal), sd = beta_sd)
  } else {
    beta[causal] <- sample(c(-1, 1), length(causal), replace = TRUE) *
      runif(length(causal), 0.5, 1)
  }
  beta
}

simulate_architecture <- function(arch, seed) {
  set.seed(seed)
  row_block <- rep(seq_len(n_blocks), each = block_size)

  # Keep this branch synchronized with Figure 1 through the generation of the
  # unit-scale random effect. Figure 2 is therefore a repeated extension of
  # the illustrative block example rather than a separately tuned simulation.
  if (arch == "Block") {
    block_component <- matrix(rnorm(n_blocks * p), n_blocks, p)
    individual_component <- matrix(rnorm(n * p), n, p)
    X <- sqrt(rho) * block_component[row_block, , drop = FALSE] +
      sqrt(1 - rho) * individual_component
    X <- scale(X)

    causal <- sample(seq_len(p), n_causal)
    beta <- draw_beta(causal)

    g_unit <- sqrt(rho) * rnorm(n_blocks)[row_block] +
      sqrt(1 - rho) * rnorm(n)
    epsilon_unit <- rnorm(n)
    Sigma <- outer(row_block, row_block, "==") * rho
    diag(Sigma) <- 1
  } else {
    blocks <- lapply(seq_len(n_blocks), function(i) {
      make_base_block(arch, block_size)
    })
    Sigma <- as.matrix(Matrix::bdiag(blocks))
    X <- transform_independent_rows(matrix(rnorm(n * p), n, p), blocks)
    X <- scale(X)

    causal <- sample(seq_len(p), n_causal)
    beta <- draw_beta(causal)

    g_unit <- as.vector(
      transform_independent_rows(matrix(rnorm(n), n, 1L), blocks)
    )
    epsilon_unit <- rnorm(n)
  }

  list(
    X = X,
    beta = beta,
    causal = causal,
    g_unit = g_unit,
    epsilon_unit = epsilon_unit,
    Sigma = Sigma
  )
}

credible_set_metrics <- function(fit, causal) {
  sets <- fit$sets$cs
  if (is.null(sets) || length(sets) == 0L) {
    return(c(total_cs = 0, false_cs = 0, power = 0, fdr = 0))
  }
  false <- sum(!vapply(sets, function(set) any(set %in% causal), logical(1)))
  covered <- intersect(unique(unlist(sets, use.names = FALSE)), causal)
  c(
    total_cs = length(sets),
    false_cs = false,
    power = length(covered) / length(causal),
    fdr = false / length(sets)
  )
}

run_fit <- function(method, fit_call, causal) {
  fit_warnings <- character()
  start <- proc.time()[["elapsed"]]
  raw_fit <- tryCatch(
    withCallingHandlers(
      fit_call(),
      warning = function(w) {
        fit_warnings <<- c(fit_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
  runtime <- proc.time()[["elapsed"]] - start

  if (inherits(raw_fit, "error")) {
    model <- NULL
    metrics <- c(total_cs = NA, false_cs = NA, power = NA, fdr = NA)
    converged <- NA
    sigma2_est <- NA_real_
    sigma_g2_est <- NA_real_
    error <- conditionMessage(raw_fit)
  } else {
    model <- if (inherits(raw_fit, "susieLMM")) raw_fit$model else raw_fit
    metrics <- credible_set_metrics(model, causal)
    converged <- if (is.null(model$converged)) NA else isTRUE(model$converged)
    sigma2_est <- if (inherits(raw_fit, "susieLMM")) {
      as.numeric(raw_fit$sigma2)
    } else if (!is.null(model$sigma2)) {
      as.numeric(model$sigma2)
    } else {
      NA_real_
    }
    sigma_g2_est <- if (inherits(raw_fit, "susieLMM")) {
      as.numeric(raw_fit$sigma_g2)
    } else {
      NA_real_
    }
    error <- NA_character_
  }

  list(
    model = model,
    row = data.frame(
      method = method,
      total_cs = unname(metrics[["total_cs"]]),
      false_cs = unname(metrics[["false_cs"]]),
      power = unname(metrics[["power"]]),
      fdr = unname(metrics[["fdr"]]),
      converged = converged,
      runtime_sec = unname(runtime),
      sigma2_est = sigma2_est,
      sigma_g2_est = sigma_g2_est,
      warning = if (length(fit_warnings) == 0L) NA_character_ else {
        paste(unique(fit_warnings), collapse = " | ")
      },
      error = error,
      stringsAsFactors = FALSE
    )
  )
}

susie_version <- as.character(utils::packageVersion("susieR"))
susie_lmm_version <- tryCatch(
  as.character(utils::packageVersion("susieLMM")),
  error = function(e) source_version
)

results <- list()
result_index <- 0L
for (arch in architectures) {
  simulated <- simulate_architecture(arch, rep_id)
  sparse_signal <- as.vector(simulated$X %*% simulated$beta)

  for (sigma_g2 in sigma_g2_values) {
    y <- sparse_signal + sqrt(sigma_g2) * simulated$g_unit +
      sqrt(sigma_e2) * simulated$epsilon_unit

    fit_specs <- list(
      susie = list(
        label = "SuSiE",
        call = function() susieR::susie(
          simulated$X,
          y,
          L = n_effects,
          standardize = FALSE,
          max_iter = susie_max_iter,
          verbose = FALSE
        )
      ),
      inf = list(
        label = "SuSiE-inf (MoM)",
        call = function() susieR::susie(
          simulated$X,
          y,
          L = n_effects,
          standardize = FALSE,
          unmappable_effects = "inf",
          estimate_residual_method = "MoM",
          max_iter = susie_max_iter,
          verbose = FALSE
        )
      ),
      ash = list(
        label = "SuSiE-ash",
        call = function() susieR::susie(
          simulated$X,
          y,
          L = n_effects,
          standardize = FALSE,
          unmappable_effects = "ash",
          slot_prior = susieR::slot_prior_betabinom(1, 1),
          max_iter = susie_max_iter,
          verbose = FALSE
        )
      ),
      lmm = list(
        label = "susieLMM",
        call = function() susieLMM(
          simulated$X,
          y,
          simulated$Sigma,
          L = n_effects,
          standardize = FALSE,
          inner_max_iter = inner_max_iter,
          final_max_iter = susie_max_iter,
          diagnostics = FALSE,
          verbose = FALSE
        )
      )
    )

    method_fits <- lapply(method_keys, function(method_key) {
      specification <- fit_specs[[method_key]]
      run_fit(specification$label, specification$call, simulated$causal)
    })
    names(method_fits) <- method_keys

    if (
      "susie" %in% method_keys && "lmm" %in% method_keys &&
      !is.null(method_fits$susie$model) && !is.null(method_fits$lmm$model)
    ) {
      pip_difference <- abs(
        method_fits$susie$model$pip - method_fits$lmm$model$pip
      )
      max_abs_pip_diff <- max(pip_difference)
      mean_abs_pip_diff <- mean(pip_difference)
    } else {
      max_abs_pip_diff <- NA_real_
      mean_abs_pip_diff <- NA_real_
    }
    fits <- do.call(rbind, lapply(method_fits, `[[`, "row"))
    fits$max_abs_pip_diff <- max_abs_pip_diff
    fits$mean_abs_pip_diff <- mean_abs_pip_diff

    result_index <- result_index + 1L
    results[[result_index]] <- cbind(
      data.frame(
        rep = rep_id,
        arch = arch,
        sigma_g2 = sigma_g2,
        sigma_e2 = sigma_e2,
        variance_ratio = sigma_g2 / sigma_e2,
        structured_fraction = sigma_g2 / (sigma_g2 + sigma_e2),
        n_blocks = n_blocks,
        block_size = block_size,
        rho = rho,
        beta_mode = beta_mode,
        beta_sd = if (beta_mode == "normal") beta_sd else NA_real_,
        beta_sum_squares = sum(simulated$beta^2),
        beta_min_abs = min(abs(simulated$beta[simulated$causal])),
        beta_max_abs = max(abs(simulated$beta[simulated$causal])),
        er_min_eigenvalue = er_min_eigenvalue,
        inner_max_iter = inner_max_iter,
        susie_version = susie_version,
        susieLMM_version = susie_lmm_version,
        stringsAsFactors = FALSE
      ),
      fits
    )
  }
}

result <- do.call(rbind, results)
output_file <- file.path(out_dir, sprintf("rep_%03d.rds", rep_id))
temporary_file <- tempfile(pattern = ".figure2_", tmpdir = out_dir)
saveRDS(result, temporary_file)
if (!file.rename(temporary_file, output_file)) {
  unlink(temporary_file)
  stop("Could not atomically move the result into place: ", output_file)
}
message("Wrote ", normalizePath(output_file))
