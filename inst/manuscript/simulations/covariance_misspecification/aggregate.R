#!/usr/bin/env Rscript
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(dirname(script), "common.R"))
suppressPackageStartupMessages(library(dplyr))
stopifnot(file.exists(file.path(run_dir, "PILOT_OK")))
files <- file.path(run_dir, "results", sprintf("task_%03d.rds", 1:400))
stopifnot(all(file.exists(files)))
outputs <- lapply(files, readRDS)
rows <- bind_rows(lapply(outputs, `[[`, "rows"))
expected <- expand.grid(rep = 1:100, arch = architectures,
                        sigma_g2 = sigma_grid, kappa = kappa_grid)
key <- function(x) do.call(paste, c(x[c("rep", "arch", "sigma_g2", "kappa")], sep = "/"))
stopifnot(nrow(rows) == 8000L, !anyDuplicated(key(rows)),
          setequal(key(rows), key(expected)), all(rows$error == ""),
          all(is.finite(rows$power)), all(is.finite(rows$fdr)),
          !anyNA(rows[c("inner_converged", "outer_converged")]))
# Recount every plotted result from its retained native credible sets.
for (out in outputs) {
  stopifnot(nrow(out$rows) == 20L, length(out$fits) == 20L)
  for (j in 1:20) {
    m <- credible_set_metrics(out$fits[[j]], out$causal)
    stopifnot(isTRUE(all.equal(unname(m), unname(unlist(out$rows[j, names(m)])))))
  }
  if (out$rows$arch[1] == "Identity") {
    for (sg in sigma_grid) {
      ix <- which(out$rows$sigma_g2 == sg)
      for (j in ix) stopifnot(identical(out$fits[[j]], out$fits[[ix[1]]]))
    }
  }
}
summary <- rows %>% group_by(arch, sigma_g2, kappa) %>% summarise(
  n_replicates = n(), mean_power = mean(power), sd_power = sd(power),
  mean_fdr = mean(fdr), sd_fdr = sd(fdr),
  mean_total_cs = mean(total_cs), mean_false_cs = mean(false_cs),
  mean_sigma2_est = mean(sigma2_est), mean_sigma_g2_est = mean(sigma_g2_est),
  inner_flags = sum(!inner_converged), outer_flags = sum(!outer_converged),
  mean_covariance_relative_error = mean(covariance_relative_error), .groups = "drop")
stopifnot(nrow(summary) == 80L, all(summary$n_replicates == 100L))
write.csv(rows, file.path(run_dir, "replicates.csv"), row.names = FALSE)
write.csv(summary, file.path(run_dir, "summary.csv"), row.names = FALSE)
write.csv(filter(rows, !inner_converged | !outer_converged),
          file.path(run_dir, "convergence_flags.csv"), row.names = FALSE)
# Historical oracle agreement is reported, never silently assumed.
old_dir <- file.path(repo_root, "inst/manuscript/simulations/results/figure2")
old_files <- file.path(old_dir, sprintf("rep_%03d.rds", 1:100))
comparison_note <- "Historical replicate files unavailable; all oracle fits were recomputed."
if (all(file.exists(old_files))) {
  old <- bind_rows(lapply(old_files, readRDS)) %>% filter(method == "susieLMM") %>%
    select(rep, arch, sigma_g2, power, fdr, total_cs, false_cs)
  comparison <- rows %>% filter(kappa == 0) %>%
    select(rep, arch, sigma_g2, power, fdr, total_cs, false_cs) %>%
    left_join(old, by = c("rep", "arch", "sigma_g2"), suffix = c("_new", "_old"))
  stopifnot(nrow(comparison) == 1600L, !anyNA(comparison))
  metrics <- c("power", "fdr", "total_cs", "false_cs")
  discrepancy <- sapply(metrics, function(m) max(abs(comparison[[paste0(m, "_new")]] -
                                                      comparison[[paste0(m, "_old")]])))
  write.csv(comparison, file.path(run_dir, "historical_oracle_comparison.csv"), row.names = FALSE)
  comparison_note <- paste("Maximum oracle differences versus historical Figure 2:",
                           paste(names(discrepancy), discrepancy, collapse = "; "))
}
writeLines(c("8000 fits; 100 paired replicates per condition; no missing/error outputs.",
  sprintf("Convergence flags retained: final SuSiE=%d; outer variance updates=%d.",
          sum(!rows$inner_converged), sum(!rows$outer_converged)), comparison_note,
  "All 8000 native credible-set counts independently recounted; Identity invariance passed."),
  file.path(run_dir, "RESULTS.txt"))
writeLines("All input and result checks passed.", file.path(run_dir, "AGGREGATE_OK"))
message(paste(readLines(file.path(run_dir, "RESULTS.txt")), collapse = "\n"))
