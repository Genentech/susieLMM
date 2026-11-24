#!/usr/bin/env Rscript
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(script), "common.R"))
task <- as.integer(commandArgs(trailingOnly = TRUE)[1])
stopifnot(length(task) == 1L, !is.na(task), task %in% seq_len(nrow(task_grid)))
rep <- task_grid$rep[task]
arch <- task_grid$arch[task]
sim <- simulate_architecture(arch, rep)
perm <- make_permutation(rep)
wrong <- sim$Sigma[perm, perm]
stopifnot(identical(sort(perm), seq_len(n)),
          max(abs(diag(wrong) - diag(sim$Sigma))) < 1e-12)
signal <- as.vector(sim$X %*% sim$beta)
rows <- fits <- list()
idx <- 0L
for (sg in sigma_grid) {
  y <- signal + sqrt(sg) * sim$g_unit + sim$epsilon_unit
  for (kappa in kappa_grid) {
    idx <- idx + 1L
    Sigma_fit <- (1 - kappa) * sim$Sigma + kappa * wrong
    warnings <- character()
    start <- proc.time()[["elapsed"]]
    fit <- tryCatch(withCallingHandlers(
      susieLMM::susieLMM(sim$X, y, Sigma_fit, L = 20,
        standardize = FALSE, inner_max_iter = 1, max_outer_iter = 100,
        final_max_iter = 1000, diagnostics = FALSE, verbose = FALSE),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
    elapsed <- proc.time()[["elapsed"]] - start
    failed <- inherits(fit, "error")
    metrics <- if (failed) c(total_cs = NA, false_cs = NA, power = NA, fdr = NA) else
      credible_set_metrics(fit$model, sim$causal)
    rows[[idx]] <- data.frame(task = task, rep = rep, arch = arch,
      sigma_g2 = sg, kappa = kappa, as.list(metrics),
      inner_converged = if (failed) NA else isTRUE(fit$model$converged),
      outer_converged = if (failed) NA else outer_converged(fit),
      outer_iterations = if (failed) NA_integer_ else max(fit$history$iter),
      sigma2_est = if (failed) NA_real_ else fit$sigma2,
      sigma_g2_est = if (failed) NA_real_ else fit$sigma_g2,
      covariance_relative_error = norm(Sigma_fit - sim$Sigma, "F") / norm(sim$Sigma, "F"),
      runtime_sec = elapsed,
      warning = paste(unique(warnings), collapse = " | "),
      error = if (failed) conditionMessage(fit) else "",
      stringsAsFactors = FALSE)
    fits[[idx]] <- if (failed) list(error = conditionMessage(fit)) else
      list(pip = fit$model$pip, sets = fit$model$sets,
           history = fit$history, fit_mode = fit$fit_mode)
    message(sprintf("task=%d arch=%s rep=%d sg=%g kappa=%g power=%g fdr=%g elapsed=%.1fs",
      task, arch, rep, sg, kappa, metrics[["power"]], metrics[["fdr"]], elapsed))
  }
}
result <- list(rows = do.call(rbind, rows), fits = fits, permutation = perm,
  causal = sim$causal, beta = sim$beta, session = sessionInfo())
out <- file.path(run_dir, "results", sprintf("task_%03d.rds", task))
tmp <- tempfile(tmpdir = dirname(out))
saveRDS(result, tmp)
stopifnot(file.rename(tmp, out))
if (any(result$rows$error != "")) stop("Fit errors recorded; inspect output")
