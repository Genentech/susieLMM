args <- commandArgs(TRUE)
run_dir <- normalizePath(args[1])
reps <- as.integer(args[2]); seed <- as.integer(args[3])
source(file.path(run_dir, "code", "perturb_common.R"))
source(file.path(run_dir, "code", "susieLMM.R"))
source(file.path(run_dir, "code", "methods.R"))
stopifnot(requireNamespace("susieR", quietly = TRUE), requireNamespace("corpcor", quietly = TRUE))
b <- read_matrix(file.path(run_dir, "input", "edge_weights.csv"))
d <- read_matrix(file.path(run_dir, "input", "innovation_covariance.csv"))
a <- solve(diag(30) - b)
sigma <- a %*% d %*% t(a)
x <- -a
colnames(x) <- rownames(x) <- sprintf("G%02d", 1:30)
stopifnot(max(abs(sigma - read_matrix(file.path(run_dir, "input", "sigma_theoretical.csv")))) < 1e-12)
set.seed(seed)
noise <- function(n) list(network = matrix(rnorm(n * 30), n) %*% chol(sigma),
                          independent = matrix(rnorm(n * 30), n))
training <- noise(1000); calibration <- noise(1000); null <- noise(1000)
positive <- noise(30 * reps)
mix <- function(pair, h) sqrt(h) * pair$network + sqrt(1-h) * pair$independent
base_meta <- expand.grid(rep = seq_len(reps), target = 1:30)
meta_all <- list(); inputs <- list(); n <- 0L
diagnostics <- list()
for (h in c(0, 0.5, 0.8)) {
  c_true <- h * sigma + (1-h) * diag(30)
  controls <- mix(training, h)
  estimated <- corpcor::cov.shrink(controls, verbose = FALSE)
  shrinkage <- attr(estimated, "lambda")
  obj <- list(X = x, Sigma = sigma, true = c_true, estimated = estimated,
              W_true = whitener(c_true), W_estimated = whitener(estimated),
              W_diagonal = whitener(diag(diag(c_true))))
  inputs[[as.character(h)]] <- obj
  stopifnot(max(abs(obj$W_true %*% c_true %*% t(obj$W_true) - diag(30))) < 1e-10)
  # Gaussian likelihood and whitened quadratic form must agree.
  yy <- mix(null, h)[1, ]; rr <- yy - x[, 5]
  stopifnot(abs(drop(t(rr) %*% solve(c_true, rr)) - sum((obj$W_true %*% rr)^2)) < 1e-9)
  rows <- list(); values <- list()
  for (kind in c("calibration", "null")) {
    rows[[kind]] <- data.frame(kind = kind, target = 0L, rep = 1:1000, amplitude = 0, h = h)
    values[[kind]] <- mix(if (kind == "calibration") calibration else null, h)
  }
  for (amplitude in c(0.25, 0.5, 1)) {
    beta <- amplitude * sqrt(30) / sqrt(colSums(x^2))
    signal <- t(x[, base_meta$target, drop = FALSE]) * beta[base_meta$target]
    key <- as.character(amplitude)
    rows[[key]] <- data.frame(kind = "positive", target = base_meta$target,
                              rep = base_meta$rep, amplitude = amplitude, h = h)
    values[[key]] <- signal + mix(positive, h)
    stopifnot(max(abs(sqrt(rowMeans(signal^2)) - amplitude)) < 1e-12)
  }
  current <- do.call(rbind, rows)
  current$id <- seq_len(nrow(current)) + n
  n <- n + nrow(current)
  meta_all[[as.character(h)]] <- current
  obj$Y <- do.call(rbind, values)
  obj$meta <- current
  saveRDS(obj, file.path(run_dir, paste0("input_h", h, ".rds")))
  diagnostics[[as.character(h)]] <- data.frame(h = h, shrinkage = shrinkage,
       relative_covariance_error = norm(estimated-c_true, "F") / norm(c_true, "F"),
       min_eigenvalue = min(eigen(estimated, symmetric = TRUE, only.values = TRUE)$values))
}
metadata <- do.call(rbind, meta_all)
rownames(metadata) <- NULL
write.csv(metadata, file.path(run_dir, "queries.csv"), row.names = FALSE)
write.csv(do.call(rbind, diagnostics), file.path(run_dir, "covariance_diagnostics.csv"), row.names = FALSE)
saveRDS(list(reps = reps, seed = seed, methods = methods, labels = method_labels,
             X = x, Sigma = sigma, B = b, D = d, inputs = inputs), file.path(run_dir, "config.rds"))
writeLines(capture.output(sessionInfo()), file.path(run_dir, "sessionInfo.txt"))
writeLines(c(paste("susieR", packageVersion("susieR")), paste("corpcor", packageVersion("corpcor"))),
           file.path(run_dir, "versions.txt"))

# Run all methods on null/positive cases at all h values before releasing workers.
checks <- list()
for (h in c(0, 0.5, 0.8)) {
  obj <- readRDS(file.path(run_dir, paste0("input_h", h, ".rds")))
  rows <- c(1001, 2001, 2000 + 2 * 30 * reps + 1)
  for (i in rows) for (method in methods) {
    fit <- fit_query(method, obj$Y[i, ], obj)
    if (length(fit$scores) != 30 || !all(is.finite(fit$scores)) || fit$error != "") {
      print(fit)
      stop(sprintf("Preflight failed: h=%s row=%s method=%s", h, i, method))
    }
    # Native outer convergence is recorded rather than used to invalidate the
    # well-defined fixed-covariance experiment.
    if (method != "susielmm_native") stopifnot(fit$converged)
    checks[[length(checks)+1]] <- data.frame(h = h, row = i, method = method,
       converged = fit$converged, retry = fit$retry, warning = fit$warning)
  }
}
# Under h=0, oracle and diagonal transforms are exactly the identity.
obj <- inputs[["0"]]; yy <- mix(null, 0)[1, ]
f1 <- fit_query("oracle_cov", yy, obj); f2 <- fit_query("diagonal_cov", yy, obj)
stopifnot(max(abs(f1$scores-f2$scores)) < 1e-12)
write.csv(do.call(rbind, checks), file.path(run_dir, "preflight.csv"), row.names = FALSE)
writeLines("Preparation and likelihood checks passed.", file.path(run_dir, "PREPARED"))
cat("Prepared", nrow(metadata), "queries;", length(methods), "methods.\n")
