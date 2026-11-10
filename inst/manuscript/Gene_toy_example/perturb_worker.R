args <- commandArgs(TRUE)
run_dir <- normalizePath(args[1]); task <- as.integer(args[2]); chunk <- as.integer(args[3])
stopifnot(file.exists(file.path(run_dir, "PREPARED")))
source(file.path(run_dir, "code", "perturb_common.R"))
source(file.path(run_dir, "code", "susieLMM.R"))
source(file.path(run_dir, "code", "methods.R"))
methods <- readRDS(file.path(run_dir, "config.rds"))$methods
metadata <- read.csv(file.path(run_dir, "queries.csv"))
indices <- seq.int((task-1)*chunk+1, min(task*chunk, nrow(metadata)))
stopifnot(min(indices) <= nrow(metadata))
records <- list(); score_rows <- list(); count <- 0L; last_h <- NA_real_
for (i in indices) {
  meta <- metadata[i, ]
  if (is.na(last_h) || meta$h != last_h) {
    obj <- readRDS(file.path(run_dir, paste0("input_h", meta$h, ".rds")))
    last_h <- meta$h
  }
  local <- match(meta$id, obj$meta$id)
  y <- obj$Y[local, ]
  for (method in methods) {
    started <- proc.time()[3]
    fit <- fit_query(method, y, obj)
    elapsed <- proc.time()[3] - started
    valid <- fit$converged && all(is.finite(fit$scores)) && fit$error == ""
    top <- if (valid) which.max(fit$scores) else NA_integer_
    tied <- if (valid) sum(abs(fit$scores-max(fit$scores)) < 1e-12) else NA_integer_
    ncs <- length(fit$sets)
    true_sets <- if (meta$target > 0) sum(vapply(fit$sets, function(s) meta$target %in% s, logical(1))) else 0L
    count <- count+1L
    records[[count]] <- cbind(meta, data.frame(method = method, valid = valid,
       score = if (valid) max(fit$scores) else NA_real_, top = top, ties = tied,
       correct = if (valid) meta$target > 0 && top == meta$target else NA,
       rank = if (valid && meta$target > 0) rank(-fit$scores, ties.method = "average")[meta$target] else NA_real_,
       ncs = if (valid) ncs else NA_integer_, false_cs = if (valid) ncs-true_sets else NA_integer_,
       recovery = if (valid) true_sets > 0 else NA, set_size_sum = if (valid) sum(lengths(fit$sets)) else NA_integer_,
       retry = fit$retry, iterations = fit$iterations, elapsed = elapsed,
       sigma2 = fit$sigma2, sigma_g2 = fit$sigma_g2, warning = fit$warning, error = fit$error))
    score_rows[[count]] <- fit$scores
  }
}
result <- list(records = do.call(rbind, records), scores = do.call(rbind, score_rows))
path <- file.path(run_dir, "chunks", sprintf("chunk_%04d.rds", task))
saveRDS(result, paste0(path, ".tmp")); stopifnot(file.rename(paste0(path, ".tmp"), path))
cat("Completed", length(indices), "queries;", sum(!result$records$valid), "invalid fits.\n")
