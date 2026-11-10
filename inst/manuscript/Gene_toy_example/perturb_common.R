options(stringsAsFactors = FALSE)
reference_library <- Sys.getenv("GENE_NETWORK_RLIB", "")
if (nzchar(reference_library)) .libPaths(c(reference_library, .libPaths()))
suppressPackageStartupMessages(library(susieR))
stopifnot(as.character(packageVersion("susieR")) == "0.16.6")
methods <- c("pearson", "susie", "control_cov", "oracle_cov", "diagonal_cov", "control_var",
             "susie_centered", "susielmm_native")
method_labels <- c(pearson = "Pearson", susie = "SuSiE", control_cov = "SuSiE + control covariance",
                   oracle_cov = "SuSiE + oracle covariance", diagonal_cov = "SuSiE + diagonal covariance",
                   control_var = "SuSiE + control variance",
                   susie_centered = "SuSiE (centered)", susielmm_native = "susieLMM (native)")
read_matrix <- function(path) as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
whitener <- function(covariance) solve(t(chol(covariance)))
outer_converged <- function(fit) {
  h <- fit$history
  if (identical(fit$fit_mode, "susie_identity_fallback")) return(TRUE)
  if (nrow(h) < 2) return(FALSE)
  last <- tail(h, 2)
  all(abs(diff(last$sigma2)) / max(last$sigma2[1], 1e-8) < 1e-4,
      abs(diff(last$sigma_g2)) / max(last$sigma_g2[1], 1e-8) < 1e-4)
}

fit_query <- function(method, y, obj) {
  if (method == "pearson") return(list(scores = abs(drop(cor(obj$X, y))),
                                      sets = list(), converged = TRUE, retry = FALSE,
                                      warning = "", error = "", iterations = 0,
                                      sigma2 = NA_real_, sigma_g2 = NA_real_))
  captured <- character()
  error <- ""
  result <- tryCatch(withCallingHandlers({
    run <- function(limit) {
      if (method == "susielmm_native") {
        return(susieLMM(obj$X, y, obj$estimated / mean(diag(obj$estimated)),
                        L = 3, standardize = FALSE, max_outer_iter = limit,
                        inner_max_iter = 1, final_max_iter = limit,
                        diagnostics = FALSE, verbose = FALSE))
      }
      w <- switch(method, control_cov = obj$W_estimated, oracle_cov = obj$W_true,
                  diagonal_cov = obj$W_diagonal,
                  control_var = diag(30) / sqrt(mean(diag(obj$estimated))), diag(30))
      args <- list(X = w %*% obj$X, y = drop(w %*% y), L = 3,
                   standardize = FALSE, intercept = method == "susie_centered",
                   estimate_prior_variance = TRUE, coverage = 0.95,
                   min_abs_corr = 0.5, max_iter = limit, tol = 1e-3,
                   verbose = FALSE)
      if (method %in% c("control_cov", "oracle_cov", "diagonal_cov", "control_var")) {
        args$estimate_residual_variance <- FALSE
        args$residual_variance <- 1
      } else args$estimate_residual_variance <- TRUE
      do.call(susieR::susie, args)
    }
    extract <- function(fit) if (method == "susielmm_native") fit$model else fit
    valid <- function(fit) isTRUE(extract(fit)$converged) &&
      (method != "susielmm_native" || outer_converged(fit))
    fit <- run(100)
    retry <- !valid(fit)
    if (retry) fit <- run(1000)
    m <- extract(fit)
    sets <- m$sets$cs
    if (is.null(sets)) sets <- list()
    list(scores = as.numeric(m$pip), sets = sets, converged = valid(fit),
         retry = retry, iterations = if (method == "susielmm_native") nrow(fit$history) else m$niter,
         sigma2 = if (method == "susielmm_native") fit$sigma2 else m$sigma2,
         sigma_g2 = if (method == "susielmm_native") fit$sigma_g2 else NA_real_)
  }, warning = function(w) { captured <<- c(captured, conditionMessage(w)); invokeRestart("muffleWarning") }),
  error = function(e) { error <<- conditionMessage(e); NULL })
  if (is.null(result)) result <- list(scores = rep(NA_real_, 30), sets = list(),
                                     converged = FALSE, retry = NA, iterations = NA,
                                     sigma2 = NA_real_, sigma_g2 = NA_real_)
  result$warning <- paste(unique(captured), collapse = " | ")
  result$error <- error
  result
}
