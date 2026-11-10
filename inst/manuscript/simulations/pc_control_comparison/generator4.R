# Helpers preserved from 38c7977816ff4b3b0a0441e0e80bd98e24cb6cd0 (figure4/additional_methods_worker.R).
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

