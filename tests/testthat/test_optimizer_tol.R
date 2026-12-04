test_that("optimizer_tol rejects invalid values before fitting", {
  X <- matrix(seq_len(12), 4, 3)
  y <- seq_len(4)
  for (value in list(NULL, numeric(), c(1e-6, 1e-8), NA_real_, NaN,
                     Inf, -Inf, 0, -1, "1e-6", TRUE)) {
    expect_error(susieLMM(X, y, diag(4), optimizer_tol = value),
                 "optimizer_tol must be a positive finite numeric scalar",
                 fixed = TRUE)
  }
})

test_that("both fitting methods use the requested scalar optimizer tolerance", {
  set.seed(20261130)
  X <- matrix(rnorm(40 * 12), 40, 12)
  y <- X[, 1] + rnorm(40)
  Sigma <- 0.4^abs(outer(seq_len(40), seq_len(40), "-"))
  fit_function <- susieLMM
  local_environment <- new.env(parent = environment(fit_function))
  seen <- numeric()
  local_environment$optimize <- function(..., tol) {
    seen <<- c(seen, tol)
    stats::optimize(..., tol = tol)
  }
  environment(fit_function) <- local_environment
  for (method in c("ELBO", "profile")) {
    for (tolerance in c(1e-6, 1e-10)) {
      seen <- numeric()
      args <- list(X = X, y = y, Sigma = Sigma, method = method, L = 2,
                   max_outer_iter = 2, diagnostics = FALSE, verbose = FALSE)
      # Exercise omission as well as explicit specification of the option.
      if (tolerance != 1e-6) args$optimizer_tol <- tolerance
      fit <- do.call(fit_function, args)
      expect_length(seen, nrow(fit$history))
      expect_true(length(seen) > 0L)
      expect_equal(seen, rep(tolerance, length(seen)))
      expect_true(all(is.finite(fit$history$elbo)))
    }
  }
})
