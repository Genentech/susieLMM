#' Get predictions from a susieLMM object
#'
#' @description Calculates predictions from a fitted susieLMM object. 
#' For "fixed" effects, only `X` is required. 
#' For "response" (BLUPs), `y` and `Sigma` must also be provided to compute the random effects.
#'
#' @param object The object (a list) returned by susieLMM.
#' @param ... Reserved for additional arguments.
#' @param fit Alias for \code{object} for direct calls to this method.
#' @param X The new design matrix.
#' @param y The response vector (required only for type = "response").
#' @param Sigma The covariance matrix (required only for type = "response").
#' @param type "response" returns fixed + random effects (BLUP). 
#'             "fixed" returns only fixed effects (X * beta). Defaults to "response".
#'
#' @return A numeric vector of predictions.
#' @export
predict.susieLMM <- function(object, X, y = NULL, Sigma = NULL,
                             type = c("response", "fixed"), ..., fit = object) {
  
  type <- match.arg(type)
  
  # 1. Recover parameters
  beta <- fit$beta
  intercept <- fit$intercept
  sigma2 <- fit$sigma2
  sigma_g2 <- fit$sigma_g2
  
  # 2. Marginal Prediction (Fixed Effects only)
  # Since beta and intercept are on the original scale, we can compute this directly!
  pred_fixed <- as.vector(intercept + X %*% beta)
  
  # IMMEDIATE RETURN for fixed type
  if (type == "fixed") {
    return(pred_fixed)
  }
  
  # 3. Conditional Prediction (Fixed + Random Effects / BLUP)
  if (is.null(y) || is.null(Sigma)) {
    stop("Both 'y' and 'Sigma' must be provided for type = 'response' (BLUP calculation).")
  }
  
  # Re-compute Eigen decomposition for the provided Sigma
  eig <- eigen(Sigma, symmetric = TRUE)
  U <- eig$vectors
  lambda <- eig$values
  
  # Residuals from fixed effects (y - y_hat)
  resid_fixed <- y - pred_fixed
  
  # Rotate residuals
  resid_rot <- t(U) %*% resid_fixed
  
  # Shrinkage factors (Wiener filter)
  shrinkage <- (sigma_g2 * lambda) / (sigma_g2 * lambda + sigma2)
  
  # Calculate z_hat
  z_hat_rot <- shrinkage * resid_rot
  z_hat <- as.vector(U %*% z_hat_rot)
  
  # Total prediction
  pred_total <- pred_fixed + z_hat

  return(pred_total)
}
