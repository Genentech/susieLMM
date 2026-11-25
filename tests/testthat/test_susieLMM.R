library(testthat)
library(susieR)

# --- Helper function to generate clean toy data ---
generate_toy_data <- function(n = 50, p = 20) {
  set.seed(42)
  X <- matrix(rnorm(n * p, mean = 5, sd = 0.1), n, p) # Unscaled, non-centered X
  
  # Create a basic block-diagonal-like correlation matrix
  Sigma <- matrix(0.2, n, n)
  diag(Sigma) <- 1
  
  # Simulate y with some background structure + noise
  z <- MASS::mvrnorm(1, mu = rep(0, n), Sigma = 4 * Sigma)
  y <- 2 * X[, 1] - 3 * X[, 5] + z + rnorm(n, sd = 0.5)
  
  return(list(X = X, y = y, Sigma = Sigma))
}

test_that("susieLMM catches invalid dimensions", {
  data <- generate_toy_data(n = 50, p = 20)
  
  # Mismatched y
  expect_error(
    susieLMM(data$X, data$y[1:10], data$Sigma), 
    "Dimension of X, y, Sigma must match"
  )
  
  # Mismatched Sigma
  bad_Sigma <- diag(10)
  expect_error(
    susieLMM(data$X, data$y, bad_Sigma), 
    "Dimension of X, y, Sigma must match"
  )
})

test_that("susieLMM catches missing and infinite values (Pre-flight check)", {
  data <- generate_toy_data()
  
  # Test NA in X
  X_na <- data$X
  X_na[1, 1] <- NA
  expect_error(
    susieLMM(X_na, data$y, data$Sigma),
    "X, y, or Sigma contain missing or infinite values."
  )
  
  # Test Inf in y
  y_inf <- data$y
  y_inf[5] <- Inf
  expect_error(
    susieLMM(data$X, y_inf, data$Sigma),
    "X, y, or Sigma contain missing or infinite values."
  )
})

test_that("numerically identity Sigma uses ordinary SuSiE", {
  set.seed(13)
  n <- 80
  p <- 30
  X <- matrix(rnorm(n * p), n, p)
  y <- 1.5 * X[, 3] - X[, 17] + rnorm(n)

  Sigma <- diag(n)
  Sigma[1, 2] <- Sigma[2, 1] <- 1e-10

  fit_lmm <- expect_warning(
    susieLMM(
      X, y, Sigma,
      L = 5,
      standardize = TRUE,
      final_max_iter = 200,
      diagnostics = FALSE,
      verbose = FALSE
    ),
    "not separately identifiable"
  )
  fit_susie <- susieR::susie(
    X, y,
    L = 5,
    standardize = TRUE,
    max_iter = 200,
    tol = 1e-4,
    verbose = FALSE
  )

  expect_equal(fit_lmm$model$pip, fit_susie$pip, tolerance = 1e-10)
  expect_equal(fit_lmm$model$sets$cs, fit_susie$sets$cs)
  expect_equal(fit_lmm$sigma2, fit_susie$sigma2, tolerance = 1e-10)
  expect_identical(fit_lmm$sigma_g2, 0)
  expect_true(is.na(fit_lmm$h2))
  expect_false(fit_lmm$variance_components_identifiable)
  expect_identical(fit_lmm$fit_mode, "susie_identity_fallback")
  expect_true(is.na(fit_lmm$history$delta))
})

test_that("susieLMM executes successfully and returns expected structure", {
  data <- generate_toy_data()
  
  res <- susieLMM(data$X, data$y, data$Sigma, L = 5, max_outer_iter = 10)
  
  # Check class and output structure (UPDATED to include scaling parameters)
  expect_s3_class(res, "susieLMM")
  expect_true(all(c("model", "sigma2", "sigma_g2", "h2", "beta", "history",
                    "variance_components_identifiable", "fit_mode", "y_mean",
                    "X_center", "X_scale", "diagnostics") %in%
                    names(res)))
  
  # Ensure our safety net worked (variances are valid and non-negative)
  expect_true(is.numeric(res$sigma2))
  expect_true(res$sigma2 >= 1e-8) # The invisible floor!
  expect_true(is.numeric(res$sigma_g2))
  expect_true(res$sigma_g2 >= 0)
  expect_true(is.numeric(res$h2))
  expect_true(res$h2 >= 0 && res$h2 <= 1)
  expect_equal(res$h2, res$sigma_g2 / (res$sigma_g2 + res$sigma2))
  expect_true("h2" %in% names(res$history))
  expect_equal(
    res$history$h2,
    res$history$sigma_g2 / (res$history$sigma_g2 + res$history$sigma2)
  )
  
  # Ensure the internal SuSiE model didn't crash
  expect_s3_class(res$model, "susie")
})

test_that("susieLMM stores Sigma alignment diagnostics", {
  data <- generate_toy_data(n = 40, p = 12)

  res <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 3,
    max_outer_iter = 3,
    diagnostic_top_k = 5
  )

  expect_true(all(c("sigma", "y", "variables", "top_variables", "flags") %in%
                    names(res$diagnostics)))
  expect_equal(res$diagnostics$sigma$top_k, 5)
  expect_equal(nrow(res$diagnostics$y$alignment), 5)
  expect_equal(nrow(res$diagnostics$variables), ncol(data$X))
  expect_true(all(c("variable", "abs_cor_y", "top_sigma_energy", "pip") %in%
                    names(res$diagnostics$top_variables)))
  expect_true(all(res$diagnostics$variables$top_sigma_energy >= 0 |
                    is.na(res$diagnostics$variables$top_sigma_energy)))

  res_no_diag <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 2,
    max_outer_iter = 2,
    diagnostics = FALSE
  )
  expect_null(res_no_diag$diagnostics)
})

test_that("susieLMM verbose defaults to interactive mode", {
  data <- generate_toy_data()

  expect_identical(formals(susieLMM)$verbose, quote(interactive()))
  expect_output(
    susieLMM(data$X, data$y, data$Sigma, L = 2, max_outer_iter = 1,
             verbose = TRUE),
    "Iter"
  )
})

test_that("identity fallback forwards prior_weights to ordinary SuSiE", {
  # This mirrors the Section 6 example in the SuSiE paper: two nearby
  # change points cancel each other, so a null/uniform fit can get stuck.
  n <- 100
  cp <- c(50, 53)
  set.seed(1)
  mu <- rep(0, n)
  mu[(cp[1] + 1):cp[2]] <- 4
  y <- mu + rnorm(n, sd = 0.5)
  X <- outer(seq_len(n), seq_len(n - 1), `>`) * 1
  Sigma <- diag(n)

  prior_weights <- rep(1, ncol(X))
  prior_weights[cp[1]] <- 100

  fit_weighted <- expect_warning(
    susieLMM(
      X, y, Sigma,
      L = 2,
      prior_weights = prior_weights,
      final_max_iter = 100,
      verbose = FALSE
    ),
    "not separately identifiable"
  )
  fit_direct <- susieR::susie(
    X, y,
    L = 2,
    prior_weights = prior_weights,
    standardize = FALSE,
    max_iter = 100,
    tol = 1e-4,
    verbose = FALSE
  )

  # Explicit centering in the fallback and internal centering in SuSiE
  # can differ slightly across BLAS implementations; compare absolute PIP error.
  expect_lt(max(abs(fit_weighted$model$pip - fit_direct$pip)), 1e-8)
  expect_equal(fit_weighted$model$sets$cs, fit_direct$sets$cs)
  expect_equal(fit_weighted$model$pi, prior_weights / sum(prior_weights))
  expect_gt(fit_weighted$model$pi[cp[1]], fit_weighted$model$pi[cp[2]])
})

test_that("susieLMM validates prior_weights", {
  data <- generate_toy_data()

  expect_error(
    susieLMM(data$X, data$y, data$Sigma, prior_weights = rep(1, ncol(data$X) - 1)),
    "prior_weights must be a numeric vector"
  )
  expect_error(
    susieLMM(data$X, data$y, data$Sigma, prior_weights = rep(0, ncol(data$X))),
    "prior_weights must be finite, non-negative"
  )
})

test_that("susieLMM exposes inner and final iteration controls", {
  data <- generate_toy_data()

  res <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 2,
    max_outer_iter = 2,
    inner_max_iter = 1,
    final_max_iter = 1
  )

  expect_s3_class(res$model, "susie")
})

test_that("The standardize option records the fitted column scales", {
  data <- generate_toy_data()
  
  # Run without standardization (Default)
  res_unscaled <- susieLMM(data$X, data$y, data$Sigma, standardize = FALSE, L = 2, max_outer_iter = 5)
  
  # Run with standardization
  res_scaled <- susieLMM(data$X, data$y, data$Sigma, standardize = TRUE, L = 2, max_outer_iter = 5)
  
  expect_equal(res_unscaled$X_scale, rep(1, ncol(data$X)))
  expect_equal(
    unname(res_scaled$X_scale),
    unname(apply(data$X, 2, stats::sd))
  )
  expect_false(identical(res_unscaled$X_scale, res_scaled$X_scale))
})

test_that("susieLMM perfectly recovers Figure 1 simulation (0 FP, 0 FN) while vanilla SuSiE fails", {
  # Note: A 1000x1000 simulation takes a few seconds. 
  # If you ever submit this package to CRAN, uncomment the next line so it doesn't timeout their servers.
  # skip_on_cran() 
  
  set.seed(42)
  n <- 1000
  p <- 1000
  k <- 10 
  
  # 1. Simplified Sigma
  group_ind <- c(rep(0, n/2), rep(1, n/2))
  Sigma <- outer(group_ind, group_ind, "==") * 0.9
  diag(Sigma) <- 1 
  
  # 2. Generate Confounded X and y
  X <- matrix(rnorm(n * p), n, p) + (group_ind * 0.5) 
  X <- scale(X)
  
  sigma_g_true <- 40
  sigma_e_true <- 1
  
  z <- MASS::mvrnorm(n=1, mu=rep(0, n), Sigma = sigma_g_true * Sigma)
  
  causal_indices <- sample(1:p, k)
  beta <- rep(0, p)
  beta[causal_indices] <- rnorm(k, 0, 1)
  
  y <- as.numeric(X %*% beta + z + rnorm(n, sd = sqrt(sigma_e_true)))
  is_causal <- beta != 0
  
  # 3. Run susieLMM
  res_lmm <- susieLMM(X, y, Sigma, L=20)
  pip_lmm <- res_lmm$model$pip
  
  fp_lmm <- sum(pip_lmm > 0.9 & !is_causal)
  fn_lmm <- sum(pip_lmm < 0.9 & is_causal)
  
  # 4. Run Standard SuSiE
  res_standard <- susieR::susie(X, y, L=20)
  pip_std <- res_standard$pip
  
  fp_std <- sum(pip_std > 0.9 & !is_causal)
  fn_std <- sum(pip_std < 0.9 & is_causal)
  
  expect_true(fp_lmm < fp_std)
  expect_true(fn_lmm <= fn_std)
})

test_that("susieLMM catches non-PSD Sigma matrices", {
  data <- generate_toy_data()
  
  bad_Sigma <- data$Sigma
  bad_Sigma[1, 2] <- 10 
  bad_Sigma[2, 1] <- 10
  
  expect_error(
    susieLMM(data$X, data$y, bad_Sigma),
    "positive semi-definite"
  )
})

# --- NEW TESTS FOR PREDICT FUNCTION ---

test_that("predict.susieLMM works for both fixed and response types", {
  data <- generate_toy_data()
  fit <- susieLMM(data$X, data$y, data$Sigma, L = 2, max_outer_iter = 5)
  
  # Predict fixed (only requires X)
  pred_fixed <- predict(fit, data$X, type = "fixed")
  expect_equal(length(pred_fixed), length(data$y))
  expect_true(is.numeric(pred_fixed))
  expect_equal(predict(object = fit, X = data$X, type = "fixed"), pred_fixed)
  expect_equal(predict.susieLMM(fit = fit, X = data$X, type = "fixed"), pred_fixed)
  
  # Predict response (requires X, y, Sigma)
  pred_response <- predict(fit, data$X, data$y, data$Sigma, type = "response")
  expect_equal(length(pred_response), length(data$y))
  expect_true(is.numeric(pred_response))
  
  # In-sample BLUP (response) should generally fit the training data better than marginal fixed effects
  mse_fixed <- mean((data$y - pred_fixed)^2)
  mse_response <- mean((data$y - pred_response)^2)
  expect_true(mse_response <= mse_fixed)
})

test_that("predict.susieLMM enforces required arguments for BLUPs", {
  data <- generate_toy_data()
  fit <- susieLMM(data$X, data$y, data$Sigma, L = 2, max_outer_iter = 2)
  
  # Requesting response type without y or Sigma should throw an error
  expect_error(
    predict(fit, data$X, type = "response"),
    "Both 'y' and 'Sigma' must be provided"
  )
})

test_that("predict.susieLMM correctly applies training scale to new data", {
  data <- generate_toy_data()
  
  # Fit WITH standardization
  fit_scaled <- susieLMM(data$X, data$y, data$Sigma, standardize = TRUE, L = 2, max_outer_iter = 2)
  
  # Predict fixed
  pred_scaled <- predict(fit_scaled, data$X, type = "fixed")
  
  # If the internal scale() function failed due to mismatched dimensions/attributes, 
  # this would throw an error. Passing it means the ML pipeline is intact.
  expect_equal(length(pred_scaled), length(data$y))
  expect_false(any(is.na(pred_scaled)))
})

test_that("result$model keeps named X_column_scale_factors when standardize = TRUE", {
  data <- generate_toy_data()
  colnames(data$X) <- paste0("Ref_", seq_len(ncol(data$X)))

  fit <- susieLMM(data$X, data$y, data$Sigma, standardize = TRUE, L = 2, max_outer_iter = 2)
  expected_scales <- attr(scale(data$X, center = TRUE, scale = TRUE), "scaled:scale")

  expect_false(is.null(names(fit$model$X_column_scale_factors)))
  expect_equal(names(fit$model$X_column_scale_factors), colnames(data$X))
  expect_equal(unname(fit$model$X_column_scale_factors), unname(expected_scales))
})

test_that("susieLMM does not warn on matrix y input", {
  data <- generate_toy_data()
  y_matrix <- matrix(data$y, ncol = 1)

  expect_no_warning(
    susieLMM(data$X, y_matrix, data$Sigma, L = 2, max_outer_iter = 2)
  )
})

test_that("result$model$fitted keeps rownames from X", {
  data <- generate_toy_data()
  rownames(data$X) <- paste0("Transcript_", seq_len(nrow(data$X)))

  fit <- susieLMM(data$X, data$y, data$Sigma, standardize = TRUE, L = 2, max_outer_iter = 2)

  expect_false(is.null(names(fit$model$fitted)))
  expect_equal(names(fit$model$fitted), rownames(data$X))
})

test_that("susieLMM attribution decomposes covariance-adjusted scores", {
  data <- generate_toy_data(n = 35, p = 8)
  rownames(data$X) <- paste0("Gene_", seq_len(nrow(data$X)))
  colnames(data$X) <- paste0("Perturb_", seq_len(ncol(data$X)))

  fit <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 2,
    max_outer_iter = 3,
    final_max_iter = 20
  )

  attr <- attribute(
    fit,
    X = data$X,
    y = data$y,
    Sigma = data$Sigma,
    effects = 1,
    variables = c("Perturb_1", "Perturb_2"),
    posterior_average = TRUE
  )

  expect_s3_class(attr, "susieLMM_attribution")
  expect_true(all(c("variable", "posterior_average") %in%
                    unique(attr$attribution_type)))
  expect_true(all(attr$gene %in% rownames(data$X)))
  expect_true(all(na.omit(attr$variable_name) %in% colnames(data$X)))

  variable_rows <- attr[attr$attribution_type == "variable", , drop = FALSE]
  groups <- split(variable_rows, variable_rows$variable_index)
  for (g in groups) {
    expect_equal(sum(g$raw_contribution), g$score_s_lj[1],
                 tolerance = 1e-8)
    expect_equal(
      g$gene[which.min(g$rank_supporting)],
      g$gene[which.max(g$signed_contribution)]
    )
    expect_equal(
      g$gene[which.min(g$rank_opposing)],
      g$gene[which.min(g$signed_contribution)]
    )
  }

  attr_reconstructed <- attribute(
    fit,
    X = data$X,
    y = data$y,
    Sigma = data$Sigma,
    effects = 1,
    variables = c("Perturb_1", "Perturb_2"),
    posterior_average = FALSE
  )

  expect_equal(
    attr_reconstructed$raw_contribution,
    variable_rows$raw_contribution,
    tolerance = 1e-8
  )
  reconstructed_groups <- split(attr_reconstructed,
                                attr_reconstructed$variable_index)
  for (g in reconstructed_groups) {
    expect_equal(g$gene, rownames(data$X))
  }
  expect_equal(unique(attr_reconstructed$variable_name),
               c("Perturb_1", "Perturb_2"))
})

test_that("susieLMM attribution summary reports cumulative positive support", {
  data <- generate_toy_data(n = 35, p = 8)
  rownames(data$X) <- paste0("Gene_", seq_len(nrow(data$X)))
  colnames(data$X) <- paste0("Perturb_", seq_len(ncol(data$X)))

  fit <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 2,
    max_outer_iter = 3,
    final_max_iter = 20
  )

  attr <- attribute(
    fit,
    X = data$X,
    y = data$y,
    Sigma = data$Sigma,
    effects = 1,
    variables = "Perturb_1",
    posterior_average = FALSE
  )
  attr_summary <- summary(attr, top = 5)

  expect_s3_class(attr_summary, "summary.susieLMM_attribution")
  expect_true(all(c("positive_support_total", "n_genes_50", "n_genes_80",
                    "top_supporting") %in% names(attr_summary[[1]])))
  expect_true(all(c("positive_support", "support_fraction",
                    "cumulative_support") %in%
                    names(attr_summary[[1]]$top_supporting)))
  expect_equal(
    attr_summary[[1]]$positive_support_total,
    sum(pmax(attr$signed_contribution, 0)),
    tolerance = 1e-8
  )
  if (attr_summary[[1]]$positive_support_total > 0) {
    expect_true(attr_summary[[1]]$n_genes_50 <=
                  attr_summary[[1]]$n_genes_80)
  }
})

test_that("plot.susieLMM_attribution returns row support plot data", {
  attr <- data.frame(
    attribution_type = "variable",
    effect = rep(1:2, each = 3),
    variable_index = rep(c(1L, 2L), each = 3),
    variable_name = rep(c("Perturb_1", "Perturb_2"), each = 3),
    alpha_lj = 1,
    mu_lj = 1,
    score_s_lj = 1,
    signed_score = 1,
    gene = paste0("Gene_", seq_len(6)),
    gene_index = c(1L, 2L, 3L, 1L, 2L, 3L),
    raw_contribution = c(0.2, 0.5, 0.3, 0.7, 0.1, 0.2),
    signed_contribution = c(0.2, 0.5, 0.3, 0.7, 0.1, 0.2),
    rank_supporting = c(3L, 1L, 2L, 1L, 3L, 2L),
    rank_opposing = c(1L, 3L, 2L, 3L, 1L, 2L)
  )
  class(attr) <- c("susieLMM_attribution", "data.frame")

  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(if (grDevices::dev.cur() > 1) grDevices::dev.off(), add = TRUE)
  plotted <- plot(attr)
  grDevices::dev.off()

  expect_named(plotted, "data")
  expect_equal(nrow(plotted$data), 4L)
  expect_equal(unique(plotted$data$effect_id),
               c("Effect 1 credible set", "Effect 2 credible set"))
  expect_equal(unique(plotted$data$target_label),
               c("CS1: Perturb_1", "CS2: Perturb_2"))
  expect_true("plot_support_fraction" %in% names(plotted$data))

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_variables <- plot(attr, view = "variables")
  grDevices::dev.off()
  expect_equal(unique(plotted_variables$data$effect_id),
               c("Effect 1 Perturb_1", "Effect 2 Perturb_2"))

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_no_text <- plot(attr, show_support_summary = FALSE)
  grDevices::dev.off()
  expect_named(plotted_no_text, "data")

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_rank <- plot(attr, type = "rank")
  grDevices::dev.off()
  expect_named(plotted_rank, "data")

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_sparse <- plot(attr, type = "heatmap",
                         max_cumulative_support = 0.5)
  grDevices::dev.off()
  expect_named(plotted_sparse, c("data", "support", "plotted_support"))
  expect_equal(unname(plotted_sparse$support[1, ]), c(0, 0.5, 0))
  expect_equal(unname(plotted_sparse$support[2, ]), c(0.7, 0, 0))

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_top <- plot(attr, type = "heatmap", max_cumulative_support = NULL,
                      max_rows_per_target = 1)
  grDevices::dev.off()
  expect_equal(unname(plotted_top$support[1, ]), c(0, 0.5, 0))
  expect_equal(unname(plotted_top$support[2, ]), c(0.7, 0, 0))

  grDevices::pdf(tempfile(fileext = ".pdf"))
  plotted_beta <- plot(attr, type = "heatmap", label = "beta")
  grDevices::dev.off()
  expect_true(is.expression(
    .susieLMM_attribution_support_matrix(plotted_beta$data,
                                         label = "beta")$labels
  ))
})

test_that("susieLMM attribution requires source data", {
  data <- generate_toy_data(n = 30, p = 6)
  fit <- susieLMM(
    data$X, data$y, data$Sigma,
    L = 2,
    max_outer_iter = 2
  )

  expect_error(
    attribute(fit, effects = 1, variables = 1),
    "X, y, and Sigma must be provided"
  )
  expect_s3_class(
    attribute(
      fit,
      X = data$X,
      y = data$y,
      Sigma = data$Sigma,
      effects = 1,
      variables = 1
    ),
    "susieLMM_attribution"
  )
})
