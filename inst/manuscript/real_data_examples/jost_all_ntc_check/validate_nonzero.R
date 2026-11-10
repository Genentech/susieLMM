script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(script_dir, "common.R"))
meta <- readRDS(file.path(assets, "meta.rds"))
records <- lapply(meta$cell_index, function(i) readRDS(file.path(results, sprintf("cell_%05d.rds", i))))
maxima <- vapply(records, `[[`, numeric(1), "max_pip")
# Numerical checks deliberately include nonzero PIPs. Selection is solely for
# implementation validation; every NTC remains in the scientific comparison.
chosen <- unique(c(which(maxima > .95)[1], which(maxima > .05 & maxima < .9)[1]))
chosen <- chosen[!is.na(chosen)]
stopifnot(length(chosen) > 0)
X <- readRDS(file.path(assets, "X.rds"))
Sigma <- readRDS(file.path(assets, "Sigma.rds"))
checks <- lapply(chosen, function(at) {
  task <- (at-1L)%/%10L+1L
  j <- (at-1L)%%10L+1L
  chunk <- readRDS(file.path(assets, sprintf("chunk_%04d.rds", task)))
  stopifnot(identical(chunk$meta$cell_index[j], records[[at]]$cell_index))
  stock <- capture_fit(function() susieLMM::susieLMM(X, chunk$Y_raw[, j], Sigma, L=20,
                                                    diagnostics=FALSE, verbose=FALSE))
  error <- max(abs(stock$value$model$pip-records[[at]]$pip))
  stopifnot(error < 1e-7, isTRUE(stock$value$model$converged))
  data.frame(selection=if(maxima[at]>.95) "first high-PIP NTC" else "first intermediate-PIP NTC",
             public_max_pip=max(stock$value$model$pip), cached_max_pip=maxima[at],
             max_pip_error=error, n_warnings=length(stock$warnings))
})
checks <- do.call(rbind, checks)
write.csv(checks, file.path(summary_dir, "public_function_nonzero_validation.csv"), row.names=FALSE)
atomic_save(list(checks=checks, selected_cell_index=meta$cell_index[chosen]),
            file.path(assets, "nonzero_validated.rds"))
print(checks)
