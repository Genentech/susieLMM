#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: aggregate.R <result-root>")
}
result_root <- normalizePath(args[[1]], mustWork = TRUE)
result_dir <- file.path(result_root, "results")
paths <- file.path(result_dir, sprintf("check_%02d.rds", 1:7))
missing_paths <- paths[!file.exists(paths)]
if (length(missing_paths)) {
  stop("Missing result files: ", paste(basename(missing_paths), collapse = ", "))
}

records <- lapply(paths, readRDS)
format_cs <- function(cs_genes) {
  if (!length(cs_genes)) {
    return("")
  }
  sets <- vapply(cs_genes, function(genes) {
    paste0("(", paste(sort(genes), collapse = " | "), ")")
  }, character(1))
  paste(sort(sets), collapse = "; ")
}

versions <- unique(vapply(records, function(x) {
  paste(unname(x$package_versions), collapse = "/")
}, character(1)))
if (length(versions) != 1L || versions != "0.16.6/0.0.18") {
  stop("Unexpected package versions: ", paste(versions, collapse = ", "))
}
hashes <- unique(vapply(records, `[[`, character(1), "data_sha256"))
if (length(hashes) != 1L) {
  stop("The seven fits did not use one common processed input.")
}

summary <- do.call(rbind, lapply(records, function(x) {
  data.frame(
    Gene = x$target_gene,
    Drug = x$drug,
    `Dose (nM)` = x$dose_nM,
    old_susie_target_in_cs = TRUE,
    old_susieLMM_target_in_cs = FALSE,
    fixed_susie_target_pip = x$susie$target_pip,
    fixed_susie_target_in_cs = x$susie$target_in_cs,
    fixed_susie_n_cs = x$susie$n_cs,
    fixed_susie_discoveries = format_cs(x$susie$cs_genes),
    fixed_susie_converged = x$susie$converged,
    fixed_susieLMM_target_pip = x$susieLMM$target_pip,
    fixed_susieLMM_target_in_cs = x$susieLMM$target_in_cs,
    fixed_susieLMM_n_cs = x$susieLMM$n_cs,
    fixed_susieLMM_discoveries = format_cs(x$susieLMM$cs_genes),
    fixed_susieLMM_converged = x$susieLMM$converged,
    fixed_susieLMM_sigma2 = x$susieLMM$sigma2,
    fixed_susieLMM_sigma_g2 = x$susieLMM$sigma_g2,
    fixed_susie_warnings = paste(x$susie$warnings, collapse = " | "),
    fixed_susieLMM_warnings = paste(x$susieLMM$warnings, collapse = " | "),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}))

old_table_path <- file.path(
  getwd(), "inst", "manuscript", "Supplementary_Table_1_All_Drugs.csv"
)
if (file.exists(old_table_path)) {
  old <- read.csv(old_table_path, check.names = FALSE, stringsAsFactors = FALSE)
  old_index <- match(
    paste(trimws(summary$Drug), summary[["Dose (nM)"]]),
    paste(trimws(old$Drug), old[["Dose (nM)"]])
  )
  if (anyNA(old_index)) {
    stop("Could not match every rerun row to the checked-in supplementary table.")
  }
  summary$old_susie_discoveries <- old[["SuSiE Discoveries"]][old_index]
  summary$old_susieLMM_discoveries <- old[["susieLMM Discoveries"]][old_index]
  summary$susie_full_cs_exact_match <-
    summary$fixed_susie_discoveries == summary$old_susie_discoveries
  summary$susieLMM_full_cs_exact_match <-
    summary$fixed_susieLMM_discoveries == summary$old_susieLMM_discoveries
}

summary_path <- file.path(result_root, "summary.csv")
write.csv(summary, summary_path, row.names = FALSE)

by_gene <- aggregate(
  cbind(
    fixed_susie = as.integer(summary$fixed_susie_target_in_cs),
    fixed_susieLMM = as.integer(summary$fixed_susieLMM_target_in_cs)
  ),
  by = list(Gene = summary$Gene),
  FUN = sum
)
by_gene$n_discrepant_pairs_checked <- as.integer(table(summary$Gene)[by_gene$Gene])
by_gene <- by_gene[, c("Gene", "n_discrepant_pairs_checked", "fixed_susie", "fixed_susieLMM")]
write.csv(by_gene, file.path(result_root, "summary_by_gene.csv"), row.names = FALSE)

report <- c(
  "# Chemical-screen susieR 0.16.6 targeted check",
  "",
  paste0("- Processed-input SHA-256: `", hashes, "`"),
  "- Packages: `susieR 0.16.6`, `susieLMM 0.0.18`",
  paste0("- Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  "",
  "The seven rows are the original SuSiE-positive/susieLMM-negative pairs that",
  "accounted for the Figure 6C deficits for BAP1, SUDS3, and BCR.",
  if (all(summary$susie_full_cs_exact_match) &&
      all(summary$susieLMM_full_cs_exact_match)) {
    "Every rerun credible-set list exactly matches the checked-in original table."
  } else {
    "At least one rerun credible-set list differs from the checked-in original table."
  },
  "",
  paste(capture.output(print(summary, row.names = FALSE)), collapse = "\n")
)
writeLines(report, file.path(result_root, "report.md"))

print(summary, row.names = FALSE)
cat("\nBy target gene:\n")
print(by_gene, row.names = FALSE)
cat("\nWrote ", summary_path, "\n", sep = "")
