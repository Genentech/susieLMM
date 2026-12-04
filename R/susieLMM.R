#' SuSiE for handling non-iid samples
#' 
#' @description
#' For \code{n} observations and \code{p} predictors, supply an
#' \code{n x p} design matrix \code{X}, a length-\code{n} response vector
#' \code{y}, and an \code{n x n} covariance matrix \code{Sigma}.
#'
#' @param X An \code{n x p} numeric design matrix, with observations in rows
#'   and predictors in columns.
#' @param y A numeric response vector of length \code{n}, in the same
#'   observation order as the rows of \code{X}.
#' @param Sigma An \code{n x n} positive semidefinite covariance matrix.
#'   Both axes must follow the observation order of \code{X} and \code{y}.
#'   We recommend scaling it as
#'   \code{Sigma / mean(diag(Sigma))}.
#' @param method "ELBO" (recommended) or "profile". ELBO accounts for posterior uncertainty.
#' @param L The number of latent factors.
#' @param prior_weights Optional prior inclusion probabilities for each column of X.
#' @param standardize Whether to standardize the covariates to variance 1.
#' @param tol The relative tolerance for convergence of the outer variance-component updates.
#' @param max_outer_iter The maximum number of block updates.
#' @param inner_max_iter The maximum number of IBSS iterations for each inner SuSiE update.
#' @param final_max_iter The maximum number of IBSS iterations for the final SuSiE refit.
#' @param diagnostics Whether to store lightweight diagnostics describing how
#'   strongly \code{y} and candidate predictors align with the leading
#'   eigenvectors of \code{Sigma}. These diagnostics reuse the eigendecomposition
#'   already computed by \code{susieLMM}.
#' @param diagnostic_top_k Number of leading \code{Sigma} eigenvectors and
#'   variables to summarize in the diagnostics.
#' @param verbose Whether to print the outer optimization trace. Defaults to
#' \code{interactive()}.
#' @param optimizer_tol Positive finite scalar passed to \code{stats::optimize}
#'   when optimizing the variance ratio \code{sigma_g2 / sigma2}. This controls
#'   the precision of each scalar optimization, separately from the outer
#'   convergence criterion \code{tol}. Defaults to \code{1e-6}. Use
#'   \code{.Machine$double.eps^0.25} to recover the previous optimizer tolerance.
#'   Unused when \code{Sigma} is numerically a scalar multiple of the identity.
#'
#' @import susieR
#' @importFrom graphics grid
#' @importFrom stats coef optimize var
#' @importFrom utils head tail
#'
#' @return A list of class "susieLMM" containing the following elements:
#' \item{model}{The inner SuSiE model fit.}
#' \item{sigma2}{The estimated variance of epsilon (residual variance).}
#' \item{sigma_g2}{The estimated scale multiplying \code{Sigma}. This is the
#' average structured variance when \code{mean(diag(Sigma)) = 1}.}
#' \item{sigma_mean_diag}{The mean diagonal of the supplied \code{Sigma}.}
#' \item{h2}{The structured variance fraction, defined as
#' \code{sigma_g2 * sigma_mean_diag / (sigma_g2 * sigma_mean_diag + sigma2)}.
#' This is \code{NA} when \code{Sigma} is numerically a scalar multiple of
#' the identity because the two
#' variance components are then not separately identifiable.}
#' \item{variance_components_identifiable}{Whether \code{sigma_g2} and
#' \code{sigma2} are separately identifiable from the supplied \code{Sigma}.}
#' \item{fit_mode}{Either \code{"susieLMM"} or
#' \code{"susie_identity_fallback"}.}
#' \item{beta}{The estimated fixed effects.}
#' \item{history}{A data frame of the optimization history including sigma2,
#' sigma_g2, h2, delta, and ELBO at each iteration.}
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(40 * 10), 40, 10)
#' Sigma <- 0.8 * diag(40) + 0.2
#' y <- 2 * X[, 1] + rnorm(40)
#' fit <- susieLMM(X, y, Sigma, L = 2, verbose = FALSE)
#' head(fit$model$pip)
#' predict(fit, X = X, type = "fixed")[1:5]
#'
#' @export
susieLMM <- function(X, y, Sigma, 
                     method = c("ELBO", "profile"),
                     L = 10, 
                     prior_weights = NULL,
                     standardize = FALSE,
                     tol = 1e-4, 
                     max_outer_iter = 100,
                     inner_max_iter = 1,
                     final_max_iter = 100,
                     diagnostics = TRUE,
                     diagnostic_top_k = 20,
                     verbose = interactive(),
                     optimizer_tol = 1e-6) {
  # check dimension of X, y, Sigma match
  if (nrow(X) != length(y) || nrow(X) != nrow(Sigma) || nrow(Sigma) != ncol(Sigma)) {
    stop("Dimension of X, y, Sigma must match")
  }
  if (!is.numeric(optimizer_tol) || length(optimizer_tol) != 1L ||
      !is.finite(optimizer_tol) || optimizer_tol <= 0) {
    stop("optimizer_tol must be a positive finite numeric scalar.")
  }
  if (!is.null(prior_weights)) {
    if (!is.numeric(prior_weights) || length(prior_weights) != ncol(X)) {
      stop("prior_weights must be a numeric vector with length equal to ncol(X).")
    }
    if (any(is.na(prior_weights)) || any(is.infinite(prior_weights)) ||
        any(prior_weights < 0) || all(prior_weights == 0)) {
      stop("prior_weights must be finite, non-negative, and contain at least one positive value.")
    }
  }
  if (!is.numeric(inner_max_iter) || length(inner_max_iter) != 1 ||
      is.na(inner_max_iter) || inner_max_iter < 1) {
    stop("inner_max_iter must be a positive numeric scalar.")
  }
  if (!is.numeric(final_max_iter) || length(final_max_iter) != 1 ||
      is.na(final_max_iter) || final_max_iter < 1) {
    stop("final_max_iter must be a positive numeric scalar.")
  }
  if (!is.logical(diagnostics) || length(diagnostics) != 1 ||
      is.na(diagnostics)) {
    stop("diagnostics must be TRUE or FALSE.")
  }
  if (!is.numeric(diagnostic_top_k) || length(diagnostic_top_k) != 1 ||
      is.na(diagnostic_top_k) || diagnostic_top_k < 1) {
    stop("diagnostic_top_k must be a positive numeric scalar.")
  }
  if (any(is.na(X)) || any(is.infinite(X)) || 
      any(is.na(y)) || any(is.infinite(y)) ||
      any(is.na(Sigma)) || any(is.infinite(Sigma))) {
    stop("X, y, or Sigma contain missing or infinite values.")
  }
  # --- Validate Sigma Structure ---
  if (any(abs(Sigma - t(Sigma)) > 1e-8)) {
    stop("Sigma must be symmetric.")
  }
  sigma_mean_diag <- mean(diag(Sigma))
  # For Sigma = cI (including c = 0), only the total variance is identifiable.
  is_identity_sigma <- sigma_mean_diag >= 0 &&
    max(abs(Sigma - sigma_mean_diag * diag(nrow(Sigma)))) <=
      1e-8 * max(abs(Sigma))

  method <- match.arg(method)
  
  # --- Setup and Centering ---
  y <- as.numeric(y)
  y_mean <- mean(y)
  y <- y - y_mean
  X <- scale(X, center = TRUE, scale = standardize)
  
  n <- nrow(X)
  p <- ncol(X)

  if (is_identity_sigma) {
    warning(
      "Sigma is numerically a scalar multiple of the identity, so sigma_g2 and ",
      "sigma2 are not separately identifiable. Fitting ordinary SuSiE and ",
      "assigning the total residual variance to sigma2 by convention.",
      call. = FALSE
    )
    return(.susieLMM_identity_fallback(
      X = X,
      y = y,
      y_mean = y_mean,
      L = L,
      prior_weights = prior_weights,
      tol = tol,
      final_max_iter = final_max_iter,
      sigma_mean_diag = sigma_mean_diag,
      standardize = standardize,
      verbose = verbose
    ))
  }
  
  # --- Eigen-decomposition of Sigma ---
  eig <- eigen(Sigma, symmetric = TRUE)
  U <- eig$vectors
  lambda <- eig$values 
  if (any(lambda < -1e-5)) {
    stop("Sigma must be positive semi-definite (eigenvalues cannot be negative).")
  }
  lambda <- pmax(lambda, 0)

  # --- Pre-rotate data (O(n^2)) ---
  y_tilde <- t(U) %*% y
  X_tilde <- t(U) %*% X

  diagnostic_info <- NULL
  if (isTRUE(diagnostics)) {
    diagnostic_info <- .susieLMM_make_diagnostics(
      X = X,
      y = y,
      U = U,
      lambda = lambda,
      y_tilde = as.vector(y_tilde),
      X_tilde = X_tilde,
      top_k = diagnostic_top_k
    )
  }
  
  if (method == "ELBO") {
    X_tilde_sq <- X_tilde^2
  }
  
  # --- Initialization ---
  delta <- 0      
  sigma2 <- as.numeric(var(y)) / 2 # Initial guess
  sigma_g2 <- 0
  
  s_fit <- NULL 
  history <- list()

  # for v0.14.x of susieR use s_init, for v0.15.x and later use model_init
  susie_init_arg <- function(init) {
    if (is.null(init)) {
      return(list())
    }
    if ("model_init" %in% names(formals(susieR::susie))) {
      return(list(model_init = init))
    }
    list(s_init = init)
  }
  
  # --- Optimization Objective (Profile Likelihood for Delta) ---
  neg_loglik_delta <- function(delta, lambda, et_sq, tau, n) {
    if(delta < 0) return(Inf)
    d_scaled <- 1 + delta * lambda
    quad_term <- (et_sq + tau) / d_scaled
    sig2_hat <- sum(quad_term) / n
    if(sig2_hat <= 0) return(Inf)
    obj <- n * log(sig2_hat) + sum(log(d_scaled))
    return(obj)
  }

  # Updated print header to include ELBO
  if (isTRUE(verbose)) {
    cat(sprintf("%4s %12s %12s %12s %12s\n", "Iter", "Sigma2", "Sigma_g2", "h2", "ELBO"))
  }
  
  for (iter in 1:max_outer_iter) {
    # -------------------------------------------------------
    # 1. Update SuSiE (Inner Loop)
    # -------------------------------------------------------
    d <- as.numeric(sigma2) * (1 + as.numeric(delta) * lambda)
    w <- 1 / sqrt(d)
    
    y_star <- y_tilde * w
    X_star <- X_tilde * w 
    
    s_fit <- suppressMessages(suppressWarnings(
      do.call(susieR::susie, c(
        list(
          X = X_star,
          y = y_star,
          L = L,
          prior_weights = prior_weights,
          estimate_residual_variance = FALSE,
          residual_variance = 1,
          estimate_prior_variance = TRUE,
          max_iter = inner_max_iter,
          intercept = FALSE,
          standardize = FALSE
        ),
        susie_init_arg(s_fit)
      ))
    ))
    
    # --- Calculate Global ELBO ---
    # Retrieve the final ELBO from the inner SuSiE run and subtract the log-determinant of V
    inner_elbo <- tail(s_fit$elbo, 1)
    log_det_V <- sum(log(d))
    current_true_elbo <- inner_elbo - 0.5 * log_det_V
    
    # -------------------------------------------------------
    # 2. Update Variance Components (Outer Loop)
    # -------------------------------------------------------
    beta_hat <- coef(s_fit)[-1] 
    y_fitted_tilde <- as.vector(X_tilde %*% beta_hat)
    e_tilde <- as.vector(y_tilde) - y_fitted_tilde
    et_sq <- e_tilde^2
    
    # Calculate the SuSiE ERSS prediction-variance correction.
    # This is exact under SuSiE's variational family q(b_1, ..., b_L) =
    # prod_l q_l(b_l): the single-effect vectors are independent, but each
    # q_l still encodes the single-nonzero-coordinate covariance structure.
    tau <- 0
    if (method == "ELBO") {
      bbar_by_effect <- s_fit$alpha * s_fit$mu
      second_moment_sum <- colSums(s_fit$alpha * s_fit$mu2)
      fitted_by_effect <- X_tilde %*% t(bbar_by_effect)
      tau <- as.vector(X_tilde_sq %*% second_moment_sum) -
        rowSums(fitted_by_effect^2)
      tau <- pmax(tau, 0)
    }
    
    # Optimization: Find optimal Delta
    # We bound delta to prevent explosion, though >0 is the main constraint
    opt_res <- optimize(neg_loglik_delta, interval = c(0, 1000000), 
                        lambda = lambda, et_sq = et_sq, tau = tau, n = n,
                        tol = optimizer_tol)
    delta_new <- opt_res$minimum
    
    # Recover Sigma2 from the closed form solution at delta_new
    d_scaled <- 1 + delta_new * lambda
    sigma2_new <- sum((et_sq + tau) / d_scaled) / n
    sigma2_new <- max(sigma2_new, 1e-8)
    sigma_g2_new <- delta_new * sigma2_new
    
    # Check convergence
    rel_diff_s2 <- abs(sigma2_new - sigma2) / max(sigma2, 1e-8)
    rel_diff_sg2 <- abs(sigma_g2_new - sigma_g2) / max(sigma_g2, 1e-8)
    
    sigma2 <- sigma2_new
    sigma_g2 <- sigma_g2_new
    delta <- delta_new
    h2 <- .susieLMM_h2(sigma_g2, sigma2, sigma_mean_diag)
    
    # Print the iteration details, now including the True ELBO
    if (isTRUE(verbose)) {
      cat(sprintf("%4d %12.5e %12.5e %12.5e %12.5f\n", iter, sigma2, sigma_g2, h2, current_true_elbo))
    }
    
    # Save to history
    history[[iter]] <- data.frame(
      iter = iter,
      sigma2 = sigma2, 
      sigma_g2 = sigma_g2, 
      h2 = h2,
      delta = delta,
      elbo = current_true_elbo
    )
    
    if (rel_diff_s2 < tol && rel_diff_sg2 < tol) {
      break
    }
  }
  
  # --- Final Re-fit ---
  d <- as.numeric(sigma2) * (1 + as.numeric(delta) * lambda)
  w <- 1 / sqrt(d)
  y_star <- y_tilde * w
  X_star <- X_tilde * w
  rownames(X_star) <- rownames(X)
  colnames(X_star) <- colnames(X)
  names(y_star) <- rownames(X)
  
  final_fit <- suppressMessages(suppressWarnings(do.call(susieR::susie, c(
    list(
      X = X_star,
      y = y_star,
      L = L,
      prior_weights = prior_weights,
      estimate_residual_variance = FALSE,
      residual_variance = 1,
      max_iter = final_max_iter,
      intercept = FALSE,
      standardize = FALSE
    ),
    susie_init_arg(s_fit)
  ))))

  # Preserve the true column scale factors from standardized training X.
  # Do not synthesize names here; keep metadata exactly as produced by scale().
  if (standardize) {
    final_fit$X_column_scale_factors <- attr(X, "scaled:scale")
  }

  # put beta back on the original, unscaled scale of X
  scale_factors <- attr(X, "scaled:scale")
  if (is.null(scale_factors)) {
    scale_factors <- rep(1, ncol(X))
  }
  beta <- colSums(final_fit$alpha * final_fit$mu) / scale_factors
  intercept <- y_mean - sum(attr(X, "scaled:center") * beta)
  names(beta) <- colnames(X)

  if (isTRUE(diagnostics)) {
    diagnostic_info <- .susieLMM_add_fit_diagnostics(
      diagnostics = diagnostic_info,
      pip = final_fit$pip,
      beta = beta,
      top_k = diagnostic_top_k
    )
  }
  
  result <- list(model = final_fit, 
              sigma2 = sigma2, 
              sigma_g2 = sigma_g2,
              h2 = .susieLMM_h2(sigma_g2, sigma2, sigma_mean_diag),
              sigma_mean_diag = sigma_mean_diag,
              variance_components_identifiable = TRUE,
              fit_mode = "susieLMM",
              intercept = intercept,
              beta = beta,
              y_mean = y_mean,
              X_center = attr(X, "scaled:center"),
              X_scale = scale_factors,
              history = do.call(rbind, history),
              diagnostics = diagnostic_info)
  class(result) <- "susieLMM"
  return(result)
}

.susieLMM_identity_fallback <- function(X, y, y_mean, L, prior_weights, tol,
                                        final_max_iter, sigma_mean_diag,
                                        standardize, verbose) {
  # Fit ordinary SuSiE, then preserve the usual susieLMM return structure.
  final_fit <- susieR::susie(
    X = X,
    y = y,
    L = L,
    prior_weights = prior_weights,
    estimate_residual_variance = TRUE,
    estimate_prior_variance = TRUE,
    max_iter = final_max_iter,
    tol = tol,
    intercept = FALSE,
    standardize = FALSE,
    verbose = verbose
  )

  if (standardize) {
    final_fit$X_column_scale_factors <- attr(X, "scaled:scale")
  }

  scale_factors <- attr(X, "scaled:scale")
  if (is.null(scale_factors)) {
    scale_factors <- rep(1, ncol(X))
  }
  beta <- colSums(final_fit$alpha * final_fit$mu) / scale_factors
  intercept <- y_mean - sum(attr(X, "scaled:center") * beta)
  names(beta) <- colnames(X)

  sigma2 <- as.numeric(final_fit$sigma2)
  history <- data.frame(
    iter = 0L,
    sigma2 = sigma2,
    sigma_g2 = 0,
    h2 = NA_real_,
    delta = NA_real_,
    elbo = utils::tail(final_fit$elbo, 1)
  )

  result <- list(
    model = final_fit,
    sigma2 = sigma2,
    sigma_g2 = 0,
    h2 = NA_real_,
    variance_components_identifiable = FALSE,
    sigma_mean_diag = sigma_mean_diag,
    fit_mode = "susie_identity_fallback",
    intercept = intercept,
    beta = beta,
    y_mean = y_mean,
    X_center = attr(X, "scaled:center"),
    X_scale = scale_factors,
    history = history,
    diagnostics = NULL
  )
  class(result) <- "susieLMM"
  result
}

.susieLMM_make_diagnostics <- function(X, y, U, lambda, y_tilde, X_tilde,
                                       top_k = 20) {
  n <- length(y)
  p <- ncol(X)
  top_k <- min(as.integer(top_k), n)
  idx <- seq_len(top_k)

  lambda_sum <- sum(lambda)
  lambda_pos <- lambda[lambda > .Machine$double.eps]
  condition_number <- if (length(lambda_pos) == 0) Inf else
    max(lambda) / min(lambda_pos)
  effective_rank <- if (sum(lambda^2) == 0) NA_real_ else
    lambda_sum^2 / sum(lambda^2)

  y_norm2 <- sum(y^2)
  y_energy <- if (y_norm2 == 0) rep(NA_real_, top_k) else
    y_tilde[idx]^2 / y_norm2
  y_alignment <- data.frame(
    eigen_index = idx,
    eigenvalue = lambda[idx],
    y_energy = y_energy,
    cumulative_y_energy = cumsum(y_energy)
  )

  x_norm2 <- colSums(X^2)
  x_top_energy <- colSums(X_tilde[idx, , drop = FALSE]^2)
  x_top_energy <- x_top_energy / x_norm2
  x_top_energy[!is.finite(x_top_energy)] <- NA_real_

  xy_cor <- as.vector(crossprod(X, y))
  xy_cor <- xy_cor / sqrt(x_norm2 * y_norm2)
  xy_cor[!is.finite(xy_cor)] <- NA_real_

  variable <- colnames(X)
  if (is.null(variable)) {
    variable <- paste0("V", seq_len(p))
  }
  variable_alignment <- data.frame(
    variable = variable,
    abs_cor_y = abs(xy_cor),
    cor_y = xy_cor,
    top_sigma_energy = x_top_energy,
    signal_overlap_score = abs(xy_cor) * sqrt(pmax(x_top_energy, 0)),
    stringsAsFactors = FALSE
  )

  expected_top_energy <- top_k / n
  y_top_energy <- sum(y_energy, na.rm = TRUE)
  flags <- c(
    dominant_sigma_direction =
      isTRUE(max(lambda, na.rm = TRUE) / lambda_sum > 0.1),
    low_effective_rank =
      isTRUE(effective_rank < min(50, n / 10)),
    y_aligned_with_top_sigma =
      isTRUE(y_top_energy > max(0.1, 5 * expected_top_energy))
  )

  list(
    sigma = list(
      n = n,
      p = p,
      lambda_min = min(lambda),
      lambda_max = max(lambda),
      condition_number = condition_number,
      effective_rank = effective_rank,
      top_eigen_fraction = max(lambda) / lambda_sum,
      top_k = top_k
    ),
    y = list(
      top_k_energy = y_top_energy,
      expected_top_k_energy = expected_top_energy,
      enrichment = y_top_energy / expected_top_energy,
      alignment = y_alignment
    ),
    variables = variable_alignment,
    flags = flags
  )
}

.susieLMM_add_fit_diagnostics <- function(diagnostics, pip, beta, top_k = 20) {
  if (is.null(diagnostics)) {
    return(NULL)
  }
  vars <- diagnostics$variables
  vars$pip <- as.numeric(pip)
  vars$abs_beta <- abs(as.numeric(beta[vars$variable]))
  vars$abs_beta[is.na(vars$abs_beta)] <- 0

  top_k <- min(as.integer(top_k), nrow(vars))
  pick <- unique(c(
    utils::head(order(vars$pip, decreasing = TRUE, na.last = NA), top_k),
    utils::head(order(vars$abs_cor_y, decreasing = TRUE, na.last = NA), top_k),
    utils::head(order(vars$top_sigma_energy, decreasing = TRUE, na.last = NA), top_k),
    utils::head(order(vars$signal_overlap_score, decreasing = TRUE, na.last = NA), top_k)
  ))

  diagnostics$variables <- vars
  diagnostics$top_variables <- vars[pick, , drop = FALSE]
  rownames(diagnostics$top_variables) <- NULL

  influential <- vars$pip > 0.1 | vars$abs_cor_y > stats::quantile(
    vars$abs_cor_y, probs = 0.99, na.rm = TRUE
  )
  expected <- diagnostics$y$expected_top_k_energy
  high_overlap <- vars$top_sigma_energy > max(0.1, 5 * expected)
  diagnostics$flags <- c(
    diagnostics$flags,
    influential_variables_overlap_top_sigma =
      any(influential & high_overlap, na.rm = TRUE)
  )
  diagnostics
}
