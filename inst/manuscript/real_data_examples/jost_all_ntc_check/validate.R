script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(script_dir, "common.R"))
chunk <- readRDS(file.path(assets, "chunk_0001.rds"))
model <- readRDS(file.path(assets, "model.rds"))
X <- readRDS(file.path(assets, "X.rds"))
Sigma <- readRDS(file.path(assets, "Sigma.rds"))
# The first NTC in the original data order is fixed before examining this run.
y <- chunk$Y_raw[, 1]
stock <- capture_fit(function() susieLMM::susieLMM(X, y, Sigma, L=20, diagnostics=FALSE, verbose=FALSE))
cached <- capture_fit(function() fit_rotated(model$X_tilde, model$X_tilde^2, model$lambda,
                                            chunk$Y_tilde[, 1], chunk$y_variance[1]))
error <- max(abs(stock$value$model$pip-cached$value$model$pip))
variance_error <- max(abs(c(stock$value$sigma2-cached$value$sigma2,
                            stock$value$sigma_g2-cached$value$sigma_g2)))
stopifnot(error < 1e-7, isTRUE(stock$value$model$converged), isTRUE(cached$value$model$converged),
          isTRUE(cached$value$outer_converged))
record <- list(cell_index=chunk$meta$cell_index[1], max_pip_error=error, variance_error=variance_error,
               public_max_pip=max(stock$value$model$pip), warnings=unique(c(stock$warnings,cached$warnings)),
               susieR_version=as.character(packageVersion("susieR")),
               susieLMM_version=as.character(packageVersion("susieLMM")))
atomic_save(record, file.path(assets, "validated.rds"))
write.csv(data.frame(max_pip_error=error, variance_error=variance_error,
                     public_max_pip=record$public_max_pip, n_warnings=length(record$warnings)),
          file.path(summary_dir, "public_function_validation.csv"), row.names=FALSE)
print(record[setdiff(names(record), "cell_index")])
