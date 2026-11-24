#' Plot ELBO convergence for susieLMM and mvSusieLMM models
#' 
#' @description Plots the true Evidence Lower Bound (ELBO) across outer iterations 
#' to diagnose convergence of the alternating SuSiE and variance-component updates.
#' 
#' @param x A \code{susieLMM} object returned by \code{susieLMM()}.
#' @param ... Additional arguments passed to the base \code{plot} function.
#' 
#' @return A plot showing the ELBO at each iteration.
#' @export
plot.susieLMM <- function(x, ...) {
  # 1. Validate the object
  if (!inherits(x, "susieLMM")) {
    stop("The provided object must be of class 'susieLMM'.")
  }
  
  # 2. Extract history
  history <- x$history
  if (is.null(history) || !"elbo" %in% colnames(history)) {
    stop("No ELBO history found in this susieLMM object. Was it fit with an older version?")
  }
  
  # 3. Create the plot
  # We use type = "b" to show both points and lines
  plot(history$iter, history$elbo, 
       type = "b", 
       pch = 16,            # Solid circles
       col = "steelblue",   # A nice, professional blue
       lwd = 1.5,           # Slightly thicker line
       xlab = "Outer iteration",
       ylab = "Evidence Lower Bound (ELBO)",
       main = "susieLMM Convergence",
       panel.first = grid(), # Adds a subtle background grid for readability
       ...)
}

#' Plot ELBO convergence for a mvSusieLMM model
#'
#' @description Plots the Evidence Lower Bound (ELBO) across outer EM
#' iterations to diagnose convergence of the multivariate Variational EM
#' algorithm.
#'
#' @param x A \code{mvSusieLMM} object returned by \code{mvSusieLMM()}.
#' @param ... Additional arguments passed to the base \code{plot} function.
#'
#' @return A plot showing the ELBO at each outer iteration.
#' @export
plot.mvSusieLMM <- function(x, ...) {
  if (!inherits(x, "mvSusieLMM")) {
    stop("The provided object must be of class 'mvSusieLMM'.")
  }

  history <- x$history
  if (is.null(history) || !"elbo" %in% colnames(history)) {
    stop("No ELBO history found in this mvSusieLMM object. Was it fit with an older version?")
  }

  plot(history$iter, history$elbo,
       type = "b",
       pch = 16,
       col = "steelblue",
       lwd = 1.5,
       xlab = "Outer EM Iteration",
       ylab = "Evidence Lower Bound (ELBO)",
       main = "mvSusieLMM Convergence",
       panel.first = grid(),
       ...)
}
