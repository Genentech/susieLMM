#!/usr/bin/env Rscript

# Validate and aggregate all Figure 2 replicate files into summary.csv.

suppressPackageStartupMessages(library(dplyr))

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
script_dir <- dirname(script_file)
repo_root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."))
input_dir <- file.path(
  repo_root, "inst", "manuscript", "simulations", "results", "figure2"
)

expected_reps <- suppressWarnings(as.integer(
  Sys.getenv("FIGURE2_EXPECTED_REPS", "100")
))
if (is.na(expected_reps) || expected_reps < 1L) {
  stop("FIGURE2_EXPECTED_REPS must be a positive integer.")
}

input_files <- list.files(
  input_dir,
  pattern = "^rep_[0-9]+[.]rds$",
  full.names = TRUE
)
if (length(input_files) == 0L) {
  stop("No Figure 2 replicate files found in ", input_dir)
}
replicates <- bind_rows(lapply(input_files, readRDS))

required_columns <- c(
  "rep", "arch", "sigma_g2", "sigma_e2", "variance_ratio", "method",
  "total_cs", "false_cs", "power", "fdr", "converged", "runtime_sec",
  "sigma2_est", "sigma_g2_est", "max_abs_pip_diff", "mean_abs_pip_diff",
  "beta_mode", "beta_sd", "beta_sum_squares", "beta_min_abs", "beta_max_abs",
  "inner_max_iter", "susie_version", "susieLMM_version", "warning", "error"
)
missing_columns <- setdiff(required_columns, names(replicates))
if (length(missing_columns) > 0L) {
  stop("Replicate files are missing columns: ", paste(missing_columns, collapse = ", "))
}

failed <- replicates %>% filter(!is.na(error) & nzchar(error))
if (nrow(failed) > 0L || anyNA(replicates[c("power", "fdr")])) {
  stop("At least one Figure 2 fit failed or has missing metrics.")
}
nonconverged <- replicates %>% filter(!is.na(converged) & !converged)
if (nrow(nonconverged) > 0L) {
  stop(nrow(nonconverged), " Figure 2 fits did not converge.")
}

architectures <- c("Identity", "Block", "ER", "AR1")
methods <- c("SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash", "susieLMM")
sigma_g2_values <- c(0.1, 1, 4, 10)
expected_grid <- expand.grid(
  rep = seq_len(expected_reps),
  arch = architectures,
  sigma_g2 = sigma_g2_values,
  method = methods,
  stringsAsFactors = FALSE
)
observed_grid <- replicates %>%
  count(rep, arch, sigma_g2, method, name = "count")
grid_check <- expected_grid %>%
  left_join(observed_grid, by = c("rep", "arch", "sigma_g2", "method"))
if (any(is.na(grid_check$count)) || any(grid_check$count != 1L)) {
  stop("The Figure 2 result set is not a complete replicate-by-condition grid.")
}

summary_results <- replicates %>%
  group_by(arch, sigma_g2, method) %>%
  summarise(
    n_replicates = n(),
    mean_power = mean(power),
    sd_power = sd(power),
    mean_fdr = mean(fdr),
    sd_fdr = sd(fdr),
    mean_sigma2_est = if (all(is.na(sigma2_est))) NA_real_ else mean(sigma2_est, na.rm = TRUE),
    mean_sigma_g2_est = if (all(is.na(sigma_g2_est))) NA_real_ else mean(sigma_g2_est, na.rm = TRUE),
    mean_max_abs_pip_diff = mean(max_abs_pip_diff),
    mean_abs_pip_diff = mean(mean_abs_pip_diff),
    beta_mode = unique(beta_mode),
    beta_sd = unique(beta_sd),
    mean_beta_sum_squares = mean(beta_sum_squares),
    mean_beta_min_abs = mean(beta_min_abs),
    mean_beta_max_abs = mean(beta_max_abs),
    inner_max_iter = unique(inner_max_iter),
    susie_version = unique(susie_version),
    susieLMM_version = unique(susieLMM_version),
    .groups = "drop"
  ) %>%
  mutate(
    arch = factor(arch, levels = architectures),
    method = factor(method, levels = methods)
  ) %>%
  arrange(arch, sigma_g2, method) %>%
  mutate(arch = as.character(arch), method = as.character(method))

if (
  nrow(summary_results) != 64L ||
  any(summary_results$n_replicates != expected_reps) ||
  any(lengths(summary_results$beta_mode) != 1L) ||
  any(lengths(summary_results$beta_sd) != 1L) ||
  any(lengths(summary_results$inner_max_iter) != 1L) ||
  any(lengths(summary_results$susie_version) != 1L) ||
  any(lengths(summary_results$susieLMM_version) != 1L)
) {
  stop("The aggregated Figure 2 summary is incomplete.")
}

output_file <- file.path(script_dir, "summary.csv")
write.csv(summary_results, output_file, row.names = FALSE, quote = FALSE)
warning_count <- sum(!is.na(replicates$warning) & nzchar(replicates$warning))
message("Wrote ", output_file, "; fits with warnings: ", warning_count)
