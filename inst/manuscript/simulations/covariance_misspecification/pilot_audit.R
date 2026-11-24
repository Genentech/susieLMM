#!/usr/bin/env Rscript
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(script), "common.R"))
# Independently import the original generator definitions without running fits.
original <- new.env(parent = globalenv())
needed <- c("make_base_block", "transform_independent_rows", "draw_beta",
            "simulate_architecture", "credible_set_metrics")
parsed <- parse(file.path(repo_root, "inst/manuscript/simulations/figure2/worker.R"))
for (expr in parsed) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      as.character(expr[[2]])[1] %in% needed) eval(expr, original)
}
for (name in needed) stopifnot(identical(body(get(name)), body(original[[name]])))
for (arch in architectures) {
  a <- simulate_architecture(arch, 1L)
  b <- original$simulate_architecture(arch, 1L)
  stopifnot(identical(a, b))
  rng <- .Random.seed
  perm <- make_permutation(1L)
  stopifnot(identical(rng, .Random.seed))
  wrong <- a$Sigma[perm, perm]
  norm_full <- norm(wrong - a$Sigma, "F")
  for (k in kappa_grid) {
    s <- (1 - k) * a$Sigma + k * wrong
    stopifnot(isSymmetric(s), max(abs(diag(s) - 1)) < 1e-12,
              abs(norm(s - a$Sigma, "F") - k * norm_full) < 1e-9)
    chol(s) # All five input covariances must be positive definite.
  }
}
pilot <- lapply(c(1, 101, 201, 301), function(task)
  readRDS(file.path(run_dir, "results", sprintf("task_%03d.rds", task))))
rows <- do.call(rbind, lapply(pilot, `[[`, "rows"))
stopifnot(nrow(rows) == 80L, all(rows$error == ""),
          all(is.finite(rows$power)), all(is.finite(rows$fdr)))
for (sg in sigma_grid) {
  indices <- which(pilot[[1]]$rows$sigma_g2 == sg)
  for (j in indices) stopifnot(identical(pilot[[1]]$fits[[j]], pilot[[1]]$fits[[indices[1]]]))
}
write.csv(rows, file.path(run_dir, "pilot.csv"), row.names = FALSE)
writeLines("Original generator equality, pairing, PSD, and Identity checks passed.",
           file.path(run_dir, "PILOT_OK"))
message("PILOT_OK; convergence flags: ", sum(!rows$inner_converged | !rows$outer_converged))
