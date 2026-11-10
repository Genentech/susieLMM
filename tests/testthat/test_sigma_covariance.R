make_covariance_test_data <- function() {
  set.seed(912)
  n <- 40
  X <- matrix(rnorm(n * 8), n, 8)
  row_sd <- seq(0.5, 3, length.out = n)
  Sigma <- outer(row_sd, row_sd) * (0.8 * diag(n) + 0.2)
  y <- 2 * X[, 1] + row_sd * rnorm(n)
  list(X = X, y = y, Sigma = Sigma)
}

test_that("susieLMM accepts general covariance and reports marginal variance fraction", {
  dat <- make_covariance_test_data()
  original_sigma <- dat$Sigma
  for (method in c("ELBO", "profile")) {
    fit <- expect_warning(susieLMM(
      dat$X, dat$y, dat$Sigma, method = method, L = 2,
      max_outer_iter = 3, verbose = FALSE
    ), NA)
    structured <- mean(diag(fit$sigma_g2 * dat$Sigma))
    expected <- structured / (structured + fit$sigma2)
    expect_equal(fit$h2, expected)
    expect_equal(summary(fit)$h2, expected)
    expect_equal(fit$sigma_mean_diag, mean(diag(dat$Sigma)))
    expect_equal(fit$history$h2,
                 fit$history$sigma_g2 * fit$sigma_mean_diag /
                   (fit$history$sigma_g2 * fit$sigma_mean_diag + fit$history$sigma2))
    expect_output(print(fit), sprintf("%0.5g", expected), fixed = TRUE)
    expect_true(fit$variance_components_identifiable)
  }
  expect_identical(dat$Sigma, original_sigma)

  # Mean-one scaling still permits unequal marginal variances.
  normalized <- dat$Sigma / mean(diag(dat$Sigma))
  fit <- expect_warning(susieLMM(
    dat$X, dat$y, normalized, L = 2, max_outer_iter = 3, verbose = FALSE
  ), NA)
  expect_equal(fit$h2, fit$sigma_g2 / (fit$sigma_g2 + fit$sigma2))
})

test_that("scalar identity covariance gives ordinary SuSiE at every scale", {
  dat <- make_covariance_test_data()
  direct <- susieR::susie(dat$X, dat$y, L = 2, standardize = FALSE,
                          max_iter = 100, tol = 1e-4, verbose = FALSE)
  for (scale in c(0, 1e-12, 1, 4, 1e12)) {
    fit <- expect_warning(susieLMM(
      dat$X, dat$y, scale * diag(nrow(dat$X)), L = 2, verbose = FALSE
    ), "not separately identifiable")
    expect_equal(fit$model$pip, direct$pip, tolerance = 1e-8)
    expect_equal(fit$sigma2, direct$sigma2, tolerance = 1e-8)
    expect_identical(fit$sigma_g2, 0)
    expect_equal(fit$sigma_mean_diag, scale)
    expect_false(fit$variance_components_identifiable)
    expect_true(is.na(fit$h2))
    expect_true(is.na(summary(fit)$h2))
  }
  # Small magnitude alone must not trigger the identity fallback.
  fit <- expect_warning(susieLMM(
    dat$X, dat$y, 1e-12 * dat$Sigma, L = 2,
    max_outer_iter = 1, verbose = FALSE
  ), NA)
  expect_true(fit$variance_components_identifiable)
})

test_that("susieLMM rejects invalid Sigma and accepts singular PSD Sigma", {
  dat <- make_covariance_test_data()
  asym <- dat$Sigma
  asym[1, 2] <- asym[1, 2] + 0.1
  expect_error(susieLMM(dat$X, dat$y, asym), "Sigma must be symmetric")
  expect_error(susieLMM(dat$X, dat$y, -diag(nrow(dat$X))),
               "Sigma must be positive semi-definite")
  invalid <- dat$Sigma
  invalid[1, 1] <- Inf
  expect_error(susieLMM(dat$X, dat$y, invalid), "missing or infinite")
  singular <- diag(c(0, rep(2, nrow(dat$X) - 1)))
  fit <- expect_warning(susieLMM(dat$X, dat$y, singular, L = 2,
                                 max_outer_iter = 2, verbose = FALSE), NA)
  expect_true(is.finite(fit$h2))
})
