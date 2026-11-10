#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7L) {
  stop(paste(
    "Usage: compare_primary.R <primary-summary-csv> <primary-mapping-csv>",
    "<sensitivity-summary-csv> <sensitivity-mapping-csv>",
    "<processed-3k-rds> <output-dir> <figure-pdf>"
  ))
}

primary_summary_path <- normalizePath(args[[1L]], mustWork = TRUE)
primary_mapping_path <- normalizePath(args[[2L]], mustWork = TRUE)
sensitivity_summary_path <- normalizePath(args[[3L]], mustWork = TRUE)
sensitivity_mapping_path <- normalizePath(args[[4L]], mustWork = TRUE)
processed_path <- normalizePath(args[[5L]], mustWork = TRUE)
output_dir <- args[[6L]]
figure_path <- args[[7L]]

suppressPackageStartupMessages(library(ggplot2))

primary_summary <- read.csv(primary_summary_path, stringsAsFactors = FALSE)
sensitivity_summary <- read.csv(sensitivity_summary_path, stringsAsFactors = FALSE)
primary_mapping <- read.csv(
  primary_mapping_path, check.names = FALSE, stringsAsFactors = FALSE
)
sensitivity_mapping <- read.csv(
  sensitivity_mapping_path, check.names = FALSE, stringsAsFactors = FALSE
)
processed <- readRDS(processed_path)
if (nrow(processed$X) != 3000L || nrow(processed$Sigma) != 3000L) {
  stop("Sensitivity processed input does not contain exactly 3,000 genes.")
}

methods <- c(
  "SuSiE (raw)",
  "RNA Fingerprinting (official)",
  "susieLMM (raw)"
)
if (!all(methods %in% primary_summary$method) ||
    !all(methods %in% sensitivity_summary$method) ||
    !all(methods %in% names(primary_mapping)) ||
    !all(methods %in% names(sensitivity_mapping))) {
  stop("Primary and sensitivity outputs do not contain the same three methods.")
}

primary_summary <- primary_summary[match(methods, primary_summary$method), ]
sensitivity_summary <- sensitivity_summary[
  match(methods, sensitivity_summary$method),
]
metric_columns <- c(
  "drugs_mapped", "drug_dose_pairs_mapped",
  "collapsed_drug_gene_associations", "shared_gene_drug_pairs",
  "same_target_pairs", "target_concordance"
)
metrics <- rbind(
  cbind(gene_set = "Primary 7,720 genes", primary_summary),
  cbind(gene_set = "Sensitivity 3,000 genes", sensitivity_summary)
)
delta <- sensitivity_summary[, c("method", metric_columns), drop = FALSE]
for (column in metric_columns) {
  delta[[paste0(column, "_primary")]] <- primary_summary[[column]]
  delta[[paste0(column, "_change")]] <-
    sensitivity_summary[[column]] - primary_summary[[column]]
}

key_index <- match(primary_mapping$response_name, sensitivity_mapping$response_name)
if (anyNA(key_index) || anyDuplicated(primary_mapping$response_name) ||
    nrow(primary_mapping) != nrow(sensitivity_mapping)) {
  stop("Primary and sensitivity mapping keys do not align.")
}
sensitivity_mapping <- sensitivity_mapping[key_index, , drop = FALSE]
condition_changes <- do.call(rbind, lapply(methods, function(method) {
  old <- primary_mapping[[method]]
  new <- sensitivity_mapping[[method]]
  category <- ifelse(
    old == "" & new == "", "No discovery in either",
    ifelse(
      old == "" & new != "", "3k gain",
      ifelse(
        old != "" & new == "", "3k loss",
        ifelse(old == new, "Same nonempty mapping", "Changed nonempty mapping")
      )
    )
  )
  counts <- table(factor(category, levels = c(
    "No discovery in either", "Same nonempty mapping",
    "Changed nonempty mapping", "3k gain", "3k loss"
  )))
  data.frame(
    method = method,
    category = names(counts),
    n = as.integer(counts),
    fraction = as.integer(counts) / length(category),
    stringsAsFactors = FALSE
  )
}))

plot_data <- metrics
plot_data$gene_set <- factor(
  plot_data$gene_set,
  levels = c("Primary 7,720 genes", "Sensitivity 3,000 genes")
)
plot_data$method <- factor(plot_data$method, levels = methods)
plot_data$label <- sprintf(
  "%.1f%%\n(%s/%s)",
  100 * plot_data$target_concordance,
  format(plot_data$same_target_pairs, big.mark = ","),
  format(plot_data$shared_gene_drug_pairs, big.mark = ",")
)
p <- ggplot(
  plot_data,
  aes(x = method, y = target_concordance, fill = gene_set)
) +
  geom_col(
    position = position_dodge2(width = 0.8, preserve = "single"),
    width = 0.72
  ) +
  geom_text(
    aes(label = label),
    position = position_dodge2(width = 0.8, preserve = "single"),
    vjust = -0.25,
    size = 3.0,
    lineheight = 0.92
  ) +
  scale_x_discrete(labels = c(
    "SuSiE (raw)" = "SuSiE",
    "RNA Fingerprinting (official)" = "RNA\nFingerprinting",
    "susieLMM (raw)" = "susieLMM"
  )) +
  scale_fill_manual(values = c(
    "Primary 7,720 genes" = "#999999",
    "Sensitivity 3,000 genes" = "#4c78a8"
  )) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(0.5, 1.22 * max(plot_data$target_concordance))),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(x = NULL, y = "Target-class concordance", fill = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top", axis.text.x = element_text(lineheight = 0.9))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)
write.csv(metrics, file.path(output_dir, "primary_vs_3k_metrics.csv"),
          row.names = FALSE)
write.csv(delta, file.path(output_dir, "primary_vs_3k_metric_changes.csv"),
          row.names = FALSE)
write.csv(condition_changes,
          file.path(output_dir, "primary_vs_3k_condition_changes.csv"),
          row.names = FALSE)
ggsave(figure_path, plot = p, width = 7.5, height = 5.0)
if (grepl("[.]pdf$", figure_path, ignore.case = TRUE)) {
  ggsave(
    sub("[.]pdf$", ".png", figure_path, ignore.case = TRUE),
    plot = p,
    width = 7.5,
    height = 5.0,
    dpi = 300
  )
}

report <- c(
  "# Chemical feature-gene sensitivity analysis",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  paste0("Selected genes: ", nrow(processed$X)),
  paste0("Vehicle cells used for Sigma: ", processed$validation$n_vehicle_cells),
  paste0("Chemical conditions: ", ncol(processed$Y)),
  "",
  "The sensitivity analysis ranks intersected Replogle-X/sci-Plex-y genes by",
  "variance across DMSO-cell SCT Pearson residuals and retains the top 3,000.",
  "",
  "## Metric changes (3,000 genes minus primary 7,720 genes)",
  "",
  "```",
  capture.output(print(delta, row.names = FALSE)),
  "```",
  "",
  "## Condition-level mapping changes",
  "",
  "```",
  capture.output(print(condition_changes, row.names = FALSE)),
  "```"
)
writeLines(report, file.path(output_dir, "SENSITIVITY_RESULTS.md"))
print(delta, row.names = FALSE)
