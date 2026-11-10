script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(script_dir, "common.R"))
stopifnot(file.exists(file.path(assets, "validated.rds")))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
chunk <- readRDS(file.path(assets, sprintf("chunk_%04d.rds", task)))
model <- readRDS(file.path(assets, "model.rds"))
X_sq <- model$X_tilde^2
for (j in seq_len(nrow(chunk$meta))) {
  path <- file.path(results, sprintf("cell_%05d.rds", chunk$meta$cell_index[j]))
  if (file.exists(path)) {
    old <- readRDS(path)
    stopifnot(identical(old$cell_name, chunk$meta$cell_name[j]))
    if (isTRUE(old$converged)) next
  }
  message("Task ", task, ": NTC ", j, "/", nrow(chunk$meta))
  set.seed(20260912L + chunk$meta$cell_index[j])
  fit <- capture_fit(function() fit_rotated(model$X_tilde, X_sq, model$lambda,
                                           chunk$Y_tilde[, j], chunk$y_variance[j]))
  initial <- list(max_pip=max(fit$value$model$pip), outer_converged=fit$value$outer_converged,
                  inner_converged=isTRUE(fit$value$model$converged), warnings=fit$warnings)
  retry <- !isTRUE(initial$outer_converged) || !isTRUE(initial$inner_converged)
  if (retry) {
    fit <- capture_fit(function() fit_rotated(model$X_tilde, X_sq, model$lambda,
                                             chunk$Y_tilde[, j], chunk$y_variance[j], 500L, 1000L))
  }
  record <- list(cell_index=chunk$meta$cell_index[j], cell_name=chunk$meta$cell_name[j],
                 max_pip=max(fit$value$model$pip), pip=fit$value$model$pip,
                 sigma2=fit$value$sigma2, sigma_g2=fit$value$sigma_g2,
                 outer_iterations=fit$value$outer_iterations,
                 converged=isTRUE(fit$value$outer_converged) && isTRUE(fit$value$model$converged),
                 initial=initial, retried=retry, warnings=unique(c(initial$warnings, fit$warnings)),
                 seconds=fit$seconds,
                 susieR_version=as.character(packageVersion("susieR")),
                 susieLMM_version=as.character(packageVersion("susieLMM")))
  atomic_save(record, path)
  rm(fit); gc()
}
