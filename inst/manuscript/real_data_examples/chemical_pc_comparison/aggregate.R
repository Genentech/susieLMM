#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop(paste(
    "Usage: aggregate.R <result-root> <pc-data-rds> <current-table-csv>",
    "<summary-output-dir> <candidate-figure-pdf>"
  ))
}

result_root <- normalizePath(args[[1]], mustWork = TRUE)
pc_path <- normalizePath(args[[2]], mustWork = TRUE)
current_table_path <- normalizePath(args[[3]], mustWork = TRUE)
summary_dir <- args[[4]]
figure_path <- args[[5]]

suppressPackageStartupMessages({
  library(ggplot2)
})

pc <- readRDS(pc_path)
n_tasks <- ncol(pc$Y_pc)
paths <- file.path(result_root, "results", sprintf("fit_%04d.rds", seq_len(n_tasks)))
missing_paths <- paths[!file.exists(paths)]
if (length(missing_paths)) {
  stop("Missing ", length(missing_paths), " result files; first: ", missing_paths[[1]])
}
records <- lapply(paths, readRDS)

task_ids <- vapply(records, `[[`, integer(1), "task_id")
response_names <- vapply(records, `[[`, character(1), "response_name")
versions <- unique(vapply(records, `[[`, character(1), "package_version"))
hashes <- unique(vapply(records, `[[`, character(1), "processed_input_sha256"))
if (!identical(task_ids, seq_len(n_tasks))) {
  stop("Task IDs are incomplete or out of order.")
}
if (!identical(response_names, colnames(pc$Y_pc))) {
  stop("Result response names do not match the PC-corrected input.")
}
if (!identical(versions, "0.16.6")) {
  stop("Unexpected susieR versions: ", paste(versions, collapse = ", "))
}
if (length(hashes) != 1L || hashes != pc$provenance$processed_input_sha256) {
  stop("Results do not share the expected processed-input hash.")
}

format_cs <- function(cs_genes) {
  if (!length(cs_genes)) {
    return("")
  }
  sets <- vapply(cs_genes, function(genes) {
    paste0("(", paste(sort(genes), collapse = " | "), ")")
  }, character(1))
  paste(sort(sets), collapse = "; ")
}

pc_discoveries <- vapply(records, function(x) format_cs(x$cs_genes), character(1))
current <- read.csv(current_table_path, check.names = FALSE, stringsAsFactors = FALSE)
if (nrow(current) != n_tasks) {
  stop("Current mapping table has ", nrow(current), " rows; expected ", n_tasks, ".")
}

meta <- pc$Y_meta
meta_index <- match(response_names, rownames(meta))
if (anyNA(meta_index)) {
  stop("Could not match every fitted response to Y_meta.")
}
meta_response_order <- meta[meta_index, , drop = FALSE]
current_keys <- paste(
  trimws(as.character(current$Drug)),
  as.numeric(current[["Dose (nM)"]]),
  sep = "\r"
)
response_keys <- paste(
  trimws(as.character(meta_response_order$product_name)),
  as.numeric(meta_response_order$dose),
  sep = "\r"
)
if (anyDuplicated(current_keys) || anyDuplicated(response_keys)) {
  stop("Drug-dose keys are not unique in the current table or response metadata.")
}
current_to_response <- match(current_keys, response_keys)
if (anyNA(current_to_response) || length(current_to_response) != n_tasks) {
  stop("Current drug-dose keys do not match the fitted response metadata.")
}
meta <- meta_response_order[current_to_response, , drop = FALSE]
pc_discoveries <- pc_discoveries[current_to_response]

mapping_table <- data.frame(
  response_name = response_names[current_to_response],
  Drug = current$Drug,
  `Dose (nM)` = current[["Dose (nM)"]],
  target = as.character(meta$target),
  pathway = as.character(meta$pathway),
  `SuSiE (raw)` = current[["SuSiE Discoveries"]],
  `SuSiE (30-control-PC residual)` = pc_discoveries,
  `susieLMM (raw)` = current[["susieLMM Discoveries"]],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

extract_genes <- function(x) {
  if (is.na(x) || x == "") {
    return(character())
  }
  unique(regmatches(x, gregexpr("[A-Za-z0-9.-]+", x))[[1]])
}

known_target_map <- c(
  "Dasatinib" = "BCR",
  "Bosutinib (SKI-606)" = "BCR",
  "Nilotinib (AMN-107)" = "BCR",
  "Flavopiridol HCl" = "CDK9",
  "GSK-LSD1 2HCl" = "KDM1A"
)
known_index <- which(trimws(mapping_table$Drug) %in% names(known_target_map))
positive_controls <- mapping_table[known_index, c("Drug", "Dose (nM)"), drop = FALSE]
positive_controls$target_gene <- unname(known_target_map[trimws(positive_controls$Drug)])
positive_controls$raw_susie_target_in_cs <- mapply(
  function(discoveries, gene) gene %in% extract_genes(discoveries),
  mapping_table[["SuSiE (raw)"]][known_index],
  positive_controls$target_gene
)
positive_controls$pc_susie_target_in_cs <- mapply(
  function(discoveries, gene) gene %in% extract_genes(discoveries),
  mapping_table[["SuSiE (30-control-PC residual)"]][known_index],
  positive_controls$target_gene
)
positive_controls$susieLMM_target_in_cs <- mapply(
  function(discoveries, gene) gene %in% extract_genes(discoveries),
  mapping_table[["susieLMM (raw)"]][known_index],
  positive_controls$target_gene
)
positive_controls$pc_susie_target_pip <- mapply(
  function(record_index, gene) unname(records[[record_index]]$pip[[gene]]),
  current_to_response[known_index],
  positive_controls$target_gene
)

score_method <- function(discovery_column, method_name) {
  associations <- do.call(rbind, lapply(seq_len(nrow(mapping_table)), function(i) {
    genes <- extract_genes(mapping_table[[discovery_column]][i])
    if (!length(genes)) {
      return(NULL)
    }
    data.frame(
      Drug = mapping_table$Drug[i],
      gene = genes,
      target = mapping_table$target[i],
      pathway = mapping_table$pathway[i],
      stringsAsFactors = FALSE
    )
  }))
  if (is.null(associations)) {
    associations <- mapping_table[FALSE, c("Drug", "target", "pathway")]
    associations$gene <- character()
  }
  associations <- unique(associations[, c("Drug", "gene", "target", "pathway")])

  pair_rows <- lapply(split(associations, associations$gene), function(gene_data) {
    if (nrow(gene_data) < 2L) {
      return(NULL)
    }
    pair_index <- t(utils::combn(seq_len(nrow(gene_data)), 2L))
    data.frame(
      gene = gene_data$gene[[1]],
      drug_a = gene_data$Drug[pair_index[, 1]],
      drug_b = gene_data$Drug[pair_index[, 2]],
      same_target = gene_data$target[pair_index[, 1]] == gene_data$target[pair_index[, 2]],
      stringsAsFactors = FALSE
    )
  })
  pairs <- do.call(rbind, pair_rows)
  if (is.null(pairs)) {
    pairs <- data.frame(same_target = logical())
  }
  if (anyNA(pairs$same_target)) {
    stop("Missing target annotations encountered in concordance pairs for ", method_name, ".")
  }

  data.frame(
    method = method_name,
    drugs_mapped = length(unique(mapping_table$Drug[mapping_table[[discovery_column]] != ""])),
    drug_dose_pairs_mapped = sum(mapping_table[[discovery_column]] != ""),
    collapsed_drug_gene_associations = nrow(associations),
    shared_gene_drug_pairs = nrow(pairs),
    same_target_pairs = sum(pairs$same_target),
    target_concordance = if (nrow(pairs)) mean(pairs$same_target) else NA_real_,
    stringsAsFactors = FALSE
  )
}

method_columns <- c(
  "SuSiE (raw)",
  "SuSiE (30-control-PC residual)",
  "susieLMM (raw)"
)
summary <- do.call(rbind, lapply(method_columns, function(method) {
  score_method(method, method)
}))

expected_raw <- summary[summary$method == "SuSiE (raw)", ]
expected_lmm <- summary[summary$method == "susieLMM (raw)", ]
if (expected_raw$same_target_pairs != 710L || expected_raw$shared_gene_drug_pairs != 5149L ||
    expected_lmm$same_target_pairs != 626L || expected_lmm$shared_gene_drug_pairs != 1666L) {
  stop("The checked-in raw-method concordance benchmarks were not reproduced.")
}

fit_diagnostics <- data.frame(
  task_id = task_ids,
  response_name = response_names,
  converged = vapply(records, `[[`, logical(1), "converged"),
  max_iter = vapply(
    records,
    function(x) if (is.null(x$max_iter)) 100L else x$max_iter,
    integer(1)
  ),
  n_iter = vapply(records, `[[`, integer(1), "n_iter"),
  n_cs = vapply(records, `[[`, integer(1), "n_cs"),
  elapsed_seconds = vapply(records, `[[`, numeric(1), "elapsed_seconds"),
  warnings = vapply(records, function(x) paste(x$warnings, collapse = " | "), character(1)),
  pc_projection_fraction = unname(pc$pc_projection_fraction),
  stringsAsFactors = FALSE
)

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(mapping_table, file.path(summary_dir, "all_drug_mappings.csv"), row.names = FALSE)
write.csv(summary, file.path(summary_dir, "concordance_summary.csv"), row.names = FALSE)
write.csv(fit_diagnostics, file.path(summary_dir, "fit_diagnostics.csv"), row.names = FALSE)
write.csv(positive_controls, file.path(summary_dir, "positive_control_calls.csv"), row.names = FALSE)

plot_data <- summary
plot_data$method <- factor(plot_data$method, levels = method_columns)
plot_data$label <- sprintf(
  "%.1f%%\n(%s/%s)",
  100 * plot_data$target_concordance,
  format(plot_data$same_target_pairs, big.mark = ","),
  format(plot_data$shared_gene_drug_pairs, big.mark = ",")
)
x_labels <- setNames(
  paste0(
    c("SuSiE\nraw", "SuSiE\nPC residual", "susieLMM\nraw"),
    "; ", plot_data$drugs_mapped, " drugs"
  ),
  method_columns
)

p <- ggplot(plot_data, aes(x = method, y = target_concordance, fill = method)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.25, size = 3.6, lineheight = 0.95) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(values = c(
    "SuSiE (raw)" = "#e66101",
    "SuSiE (30-control-PC residual)" = "#7570b3",
    "susieLMM (raw)" = "#1f78b4"
  )) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(0.5, 1.18 * max(plot_data$target_concordance))),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    x = NULL,
    y = "Target-class concordance"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(lineheight = 0.9)
  )

dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)
ggsave(figure_path, plot = p, width = 6.8, height = 4.8)
if (grepl("[.]pdf$", figure_path, ignore.case = TRUE)) {
  ggsave(sub("[.]pdf$", ".png", figure_path, ignore.case = TRUE),
        plot = p, width = 6.8, height = 4.8, dpi = 300)
}

report <- c(
  "# Chemical-screen control-PC comparison",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  paste0("Processed-input SHA-256: `", hashes, "`"),
  paste0("RNA Fingerprinting source commit: `", pc$provenance$rna_fingerprinting_commit, "`"),
  paste0("All PC-SuSiE fits converged: ", all(fit_diagnostics$converged)),
  paste0("Fits with warnings: ", sum(nzchar(fit_diagnostics$warnings))),
  "",
  "## Concordance summary",
  "",
  paste(capture.output(print(summary, row.names = FALSE)), collapse = "\n"),
  "",
  "## PC correction",
  "",
  paste0("Vehicle cells: ", pc$validation$n_vehicle_cells),
  paste0("Treated cells: ", pc$validation$n_treated_cells),
  paste0("Control PCs: ", pc$validation$n_control_pcs),
  paste0(
    "Median per-condition centered-response variance projected out: ",
    signif(stats::median(pc$pc_projection_fraction), 4)
  ),
  paste0(
    "Range projected out: ",
    paste(signif(range(pc$pc_projection_fraction), 4), collapse = " to ")
  ),
  "",
  "This comparator isolates the 30-control-PC response residualization step. It is",
  "not the full RNA Fingerprinting pipeline, which also changes screening, L,",
  "fingerprint-uncertainty calibration, credible-set filtering, and joint-effect proposals."
)
writeLines(report, file.path(summary_dir, "RESULTS.md"))

print(summary, row.names = FALSE)
cat("Wrote ", normalizePath(summary_dir), "\n", sep = "")
cat("Wrote ", normalizePath(figure_path), "\n", sep = "")
