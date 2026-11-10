#' Print a susieLMM object
#' 
#' @param x A susieLMM object.
#' @param ... Additional arguments passed to the generic print function.
#' @export
print.susieLMM <- function(x, ...) {
  cat("\nLMM-SuSiE Fit\n")
  cat("===============\n")
  
  # Print the LMM Variance Components
  identifiable <- !identical(x$variance_components_identifiable, FALSE)
  h2 <- if (!is.null(x$h2)) x$h2 else
    .susieLMM_h2(x$sigma_g2, x$sigma2, x$sigma_mean_diag)
  delta <- if (identifiable) x$sigma_g2 / x$sigma2 else NA_real_
  cat(sprintf("Structured Covariance Scale (sigma_g2)     : %0.5g\n", x$sigma_g2))
  cat(sprintf("Unstructured Residual Variance (sigma2)    : %0.5g\n", x$sigma2))
  cat(sprintf("Structured Variance Fraction (h2)          : %0.5g\n", h2))
  cat(sprintf("Variance Ratio (delta)                     : %0.5g\n", delta))
  if (!identifiable) {
    cat("Variance components are not separately identifiable; ordinary SuSiE was fitted.\n")
  }
  cat("\n")

  .print_susieLMM_diagnostic_brief(x$diagnostics)
  
  # Delegate to the inner SuSiE print method for the credible sets
  cat("--- Inner SuSiE Results ---\n")
  print(x$model, ...)
}

#' Summarize a susieLMM object
#' 
#' @param object A susieLMM object.
#' @param ... Additional arguments passed to the generic summary function.
#' @export
summary.susieLMM <- function(object, ...) {
  # Leverage susieR's built-in summary function for the inner model
  inner_summary <- summary(object$model, ...)
  
  # Bundle it with your LMM specific components
  res <- list(
    susie_summary = inner_summary,
    sigma2 = object$sigma2,
    sigma_g2 = object$sigma_g2,
    h2 = if (!is.null(object$h2)) object$h2 else
      .susieLMM_h2(object$sigma_g2, object$sigma2, object$sigma_mean_diag),
    variance_components_identifiable =
      !identical(object$variance_components_identifiable, FALSE),
    fit_mode = if (is.null(object$fit_mode)) "susieLMM" else object$fit_mode,
    diagnostics = object$diagnostics
  )
  
  class(res) <- "summary.susieLMM"
  return(res)
}

#' Print the summary of a susieLMM object
#' 
#' @param x A summary.susieLMM object.
#' @param ... Additional arguments.
#' @export
print.summary.susieLMM <- function(x, ...) {
  cat("\nSummary of LMM-SuSiE Model\n")
  cat("===========================\n")
  cat(sprintf("Structured Scale (sigma_g2)    : %0.5g\n", x$sigma_g2))
  cat(sprintf("Residual Variance (sigma2)     : %0.5g\n", x$sigma2))
  cat(sprintf("Structured Fraction (h2)       : %0.5g\n\n", x$h2))

  if (!isTRUE(x$variance_components_identifiable)) {
    cat("Variance components are not separately identifiable; ordinary SuSiE was fitted.\n\n")
  }

  .print_susieLMM_diagnostic_brief(x$diagnostics)
  
  # Print the detailed variable table from the inner susie summary
  print(x$susie_summary, ...)
}

#' Extract regression coefficients from susieLMM fit
#'
#' @param object A susieLMM fit.
#' @param ... Additional arguments passed to the generic coef method.
#' @return A vector of regression coefficients, with the intercept as the first element.
#' @export
coef.susieLMM <- function(object, ...) {
  return(c(object$intercept, object$beta))
}

.susieLMM_h2 <- function(sigma_g2, sigma2, sigma_mean_diag = 1) {
  # Older saved fits do not record the input scale.
  if (is.null(sigma_mean_diag)) sigma_mean_diag <- 1
  structured_variance <- sigma_g2 * sigma_mean_diag
  structured_variance / (structured_variance + sigma2)
}

.print_susieLMM_diagnostic_brief <- function(diagnostics) {
  if (is.null(diagnostics)) {
    return(invisible(NULL))
  }
  cat("--- Sigma Alignment Diagnostics ---\n")
  cat(sprintf(
    "Top-%d Sigma eigenvectors explain %0.3g of y energy (expected %0.3g; enrichment %0.3gx)\n",
    diagnostics$sigma$top_k,
    diagnostics$y$top_k_energy,
    diagnostics$y$expected_top_k_energy,
    diagnostics$y$enrichment
  ))
  true_flags <- names(diagnostics$flags)[diagnostics$flags]
  if (length(true_flags) == 0) {
    cat("No diagnostic flags triggered.\n\n")
  } else {
    cat("Diagnostic flags: ", paste(true_flags, collapse = ", "), "\n\n", sep = "")
  }
  invisible(NULL)
}
