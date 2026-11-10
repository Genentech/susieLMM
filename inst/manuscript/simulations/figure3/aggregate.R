#!/usr/bin/env Rscript

# Aggregate a fresh full Figure 3 simulation into the compact plotting table.

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
script_dir <- dirname(script_file)
repo_root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."))
default_result_root <- file.path(
  repo_root, "inst", "manuscript", "simulations", "results", "figure3"
)
result_root <- Sys.getenv("FIGURE3_RESULT_ROOT", default_result_root)
input_dirs <- file.path(result_root, c("p005", "p010"))

read_task_files <- function(input_dir) {
  input_files <- list.files(
    input_dir,
    pattern = "^unified_program_seed[0-9]+_.*_sg.*[.]csv$",
    full.names = TRUE
  )
  if (length(input_files) == 0L) stop("No task files in ", input_dir)
  do.call(rbind, lapply(input_files, function(input_file) {
    read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE)
  }))
}

replicates <- do.call(rbind, lapply(input_dirs, read_task_files))
required_columns <- c(
  "seed", "nuisance_probability", "effect_profile", "sigma_g2", "method",
  "power", "fdr", "converged", "warning_count", "error",
  "susieR_version", "susieLMM_version"
)
missing_columns <- setdiff(required_columns, names(replicates))
if (length(missing_columns) > 0L) {
  stop("Figure 3 results are missing columns: ", paste(missing_columns, collapse = ", "))
}
methods <- c(
  "SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash",
  "susieLMM (query controls)"
)
expected_grid <- expand.grid(
  nuisance_probability = c(0.05, 0.10),
  effect_profile = c("weak", "moderate"),
  sigma_g2 = c(0.1, 1, 4, 10),
  method = methods,
  stringsAsFactors = FALSE
)

error_present <- !is.na(replicates$error) & nzchar(replicates$error)
if (any(error_present) || anyNA(replicates[c("power", "fdr")])) {
  stop("At least one Figure 3 fit failed or has missing metrics.")
}
if (anyNA(replicates$converged) || any(!replicates$converged)) {
  stop("At least one Figure 3 fit did not report successful convergence.")
}
expected_susie_version <- Sys.getenv("FIGURE3_EXPECTED_SUSIER_VERSION", "")
observed_susie_versions <- unique(replicates$susieR_version)
if (
  nzchar(expected_susie_version) &&
  !identical(observed_susie_versions, expected_susie_version)
) {
  stop(
    "Expected susieR ", expected_susie_version,
    " but observed: ", paste(observed_susie_versions, collapse = ", ")
  )
}
warning_summary <- aggregate(
  warning_count ~ method,
  data = replicates,
  FUN = sum
)
group_id <- interaction(
  replicates[
    c("nuisance_probability", "effect_profile", "sigma_g2", "method")
  ],
  drop = TRUE,
  lex.order = TRUE
)
summary_rows <- lapply(split(replicates, group_id), function(group) {
  data.frame(
    nuisance_probability = group$nuisance_probability[[1]],
    effect_profile = group$effect_profile[[1]],
    sigma_g2 = group$sigma_g2[[1]],
    method = group$method[[1]],
    n_replicates = nrow(group),
    mean_power = mean(group$power),
    sd_power = sd(group$power),
    mean_fdr = mean(group$fdr),
    sd_fdr = sd(group$fdr),
    stringsAsFactors = FALSE
  )
})
summary_results <- do.call(rbind, summary_rows)
summary_results <- merge(
  expected_grid,
  summary_results,
  by = c("nuisance_probability", "effect_profile", "sigma_g2", "method"),
  all.x = TRUE,
  sort = FALSE
)
summary_results <- summary_results[order(
  summary_results$nuisance_probability,
  match(summary_results$effect_profile, c("weak", "moderate")),
  summary_results$sigma_g2,
  match(summary_results$method, methods)
), ]
if (
  nrow(summary_results) != 64L ||
  any(summary_results$n_replicates != 100L) ||
  anyNA(summary_results)
) {
  stop("The full 64-cell, 100-replicate Figure 3 grid is incomplete.")
}

output_columns <- c(
  "nuisance_probability", "effect_profile", "sigma_g2", "method",
  "mean_power", "sd_power", "mean_fdr", "sd_fdr"
)
output_file <- file.path(script_dir, "summary.csv")
write.csv(
  summary_results[output_columns],
  output_file,
  row.names = FALSE,
  quote = FALSE
)
message("Wrote ", output_file)
message(
  "Validated ", nrow(replicates), " fits under susieR ",
  paste(observed_susie_versions, collapse = ", "), "."
)
print(warning_summary)
