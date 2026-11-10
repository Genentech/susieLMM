#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6L) {
  stop(paste(
    "Usage: aggregate.R <baseline-ntc-csv> <baseline-topk-csv>",
    "<asset-dir> <crossfit-output-dir> <raw-figure-pdf> <summary-csv>"
  ))
}

baseline_ntc_path <- normalizePath(args[[1L]], mustWork = TRUE)
baseline_topk_path <- normalizePath(args[[2L]], mustWork = TRUE)
asset_dir <- normalizePath(args[[3L]], mustWork = TRUE)
crossfit_output_dir <- normalizePath(args[[4L]], mustWork = TRUE)
figure_path <- args[[5L]]
summary_path <- args[[6L]]

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
})

metadata <- readRDS(file.path(asset_dir, "crossfit_metadata.rds"))
manifest <- readRDS(file.path(asset_dir, "ntc_fold_manifest.rds"))
chunk_manifest <- readRDS(file.path(asset_dir, "chunk_manifest.rds"))

records <- lapply(chunk_manifest$chunk_task, function(chunk_task) {
  path <- file.path(
    crossfit_output_dir, sprintf("result_chunk_%04d.rds", chunk_task)
  )
  if (!file.exists(path)) {
    stop("Missing cross-fitted chunk result: ", path)
  }
  record <- readRDS(path)
  if (!identical(record$chunk_task, chunk_task)) {
    stop("Chunk result does not match task ", chunk_task, ".")
  }
  record
})
ntc_lmm <- do.call(rbind, lapply(records, `[[`, "results"))
ntc_lmm <- ntc_lmm[order(ntc_lmm$cell_index), , drop = FALSE]

if (nrow(ntc_lmm) != nrow(manifest) || anyDuplicated(ntc_lmm$cell_index)) {
  stop("Cross-fitted results do not contain exactly one row per NTC cell.")
}
expected <- manifest[order(manifest$cell_index), , drop = FALSE]
if (!identical(ntc_lmm$cell_index, expected$cell_index) ||
    !identical(ntc_lmm$cell_name, expected$cell_name) ||
    !identical(ntc_lmm$fold, expected$fold)) {
  stop("Cross-fitted results do not align with the held-out NTC manifest.")
}
if (any(!is.finite(ntc_lmm$max_pip_susieLMM))) {
  stop("At least one held-out NTC maximum PIP is non-finite.")
}

baseline_ntc <- utils::read.csv(baseline_ntc_path, stringsAsFactors = FALSE)
if (!identical(names(baseline_ntc), "max_pip_susie") ||
    nrow(baseline_ntc) != nrow(ntc_lmm) ||
    any(!is.finite(baseline_ntc$max_pip_susie))) {
  stop("The standard-SuSiE NTC baseline is invalid or has the wrong size.")
}

top_k <- utils::read.csv(baseline_topk_path, stringsAsFactors = FALSE)
required_topk <- c("K", "Method", "Accuracy", "n")
if (!identical(names(top_k), required_topk) ||
    !identical(sort(unique(top_k$K)), 1:200) ||
    !identical(sort(unique(top_k$Method)), sort(c("SuSiE", "susieLMM")))) {
  stop("The signal-recovery baseline is invalid.")
}
top_k <- rbind(
  top_k,
  data.frame(
    K = 1:200,
    Method = "Random",
    Accuracy = (1:200) / metadata$n_fingerprints,
    n = unique(top_k$n)[[1L]],
    stringsAsFactors = FALSE
  )
)

ntc_long <- rbind(
  data.frame(Method = "SuSiE", Max_PIP = baseline_ntc$max_pip_susie),
  data.frame(Method = "susieLMM", Max_PIP = ntc_lmm$max_pip_susieLMM)
)
ntc_long$Method <- factor(ntc_long$Method, levels = c("SuSiE", "susieLMM"))

panel_ntc <- ggplot(ntc_long, aes(x = Method, y = Max_PIP, fill = Method)) +
  geom_violin(trim = FALSE, alpha = 0.5, color = "black") +
  geom_point(
    aes(color = Method), alpha = 0.5, size = 1.2,
    position = position_jitter(width = 0.15, height = 0, seed = 20260910)
  ) +
  scale_color_manual(values = c("SuSiE" = "#d95f02", "susieLMM" = "#1f78b4")) +
  scale_fill_manual(values = c("SuSiE" = "#d95f02", "susieLMM" = "#1f78b4")) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.2), limits = c(0, 1)) +
  labs(title = "Maximum PIP in held-out NTCs", x = NULL, y = "Maximum PIP") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

top_k$Method <- factor(top_k$Method, levels = c("SuSiE", "susieLMM", "Random"))
panel_rank <- ggplot(top_k, aes(x = K, y = Accuracy, color = Method,
                               linetype = Method)) +
  geom_line(linewidth = 1) +
  geom_point(data = subset(top_k, Method != "Random"), size = 2) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_color_manual(values = c(
    "SuSiE" = "#d95f02", "susieLMM" = "#1f78b4", "Random" = "gray50"
  )) +
  scale_linetype_manual(values = c(
    "SuSiE" = "solid", "susieLMM" = "solid", "Random" = "dashed"
  )) +
  labs(
    title = "Signal Recovery Rank",
    x = "Rank (K)",
    y = "Cells with true target in Top K"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = c(0.95, 0.25),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.5),
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

figure <- (panel_ntc | panel_rank) + plot_annotation(tag_levels = "A")
dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)
ggsave(figure_path, figure, width = 12, height = 5.3, device = "pdf")

distribution_summary <- do.call(rbind, lapply(split(ntc_long$Max_PIP, ntc_long$Method),
                                                function(values) {
  data.frame(
    metric = c("NTC maximum PIP mean", "NTC maximum PIP median",
               "NTC maximum PIP standard deviation", "NTC maximum PIP equals zero"),
    threshold = c(NA, NA, NA, 0),
    estimate = c(mean(values), median(values), stats::sd(values), mean(values == 0)),
    n = length(values)
  )
}))
distribution_summary$method <- rep(names(split(ntc_long$Max_PIP, ntc_long$Method)),
                                   each = 4L)
distribution_summary <- distribution_summary[, c(
  "metric", "threshold", "method", "estimate", "n"
)]

thresholds <- c(0.05, 0.1, 0.5, 0.9, 0.95, 0.99)
threshold_summary <- do.call(rbind, lapply(thresholds, function(threshold) {
  data.frame(
    metric = "NTC maximum PIP exceedance",
    threshold = threshold,
    method = c("SuSiE", "susieLMM"),
    estimate = c(
      mean(baseline_ntc$max_pip_susie >= threshold),
      mean(ntc_lmm$max_pip_susieLMM >= threshold)
    ),
    n = nrow(ntc_lmm)
  )
}))

paired_difference <- ntc_lmm$max_pip_susieLMM - baseline_ntc$max_pip_susie
paired_summary <- data.frame(
  metric = c(
    "NTC paired maximum PIP difference mean",
    "NTC paired maximum PIP difference median",
    "NTC fraction with lower maximum PIP under susieLMM",
    "NTC fraction with higher maximum PIP under susieLMM"
  ),
  threshold = NA_real_,
  method = "susieLMM minus SuSiE",
  estimate = c(
    mean(paired_difference),
    median(paired_difference),
    mean(paired_difference < 0),
    mean(paired_difference > 0)
  ),
  n = length(paired_difference),
  stringsAsFactors = FALSE
)

rank_summary <- top_k[
  top_k$Method != "Random" & top_k$K %in% c(1, 10, 50, 100, 200),
  c("K", "Method", "Accuracy", "n")
]
names(rank_summary) <- c("threshold", "method", "estimate", "n")
rank_summary$metric <- "Top-K accuracy"
rank_summary <- rank_summary[, c("metric", "threshold", "method", "estimate", "n")]

summary <- rbind(distribution_summary, threshold_summary, paired_summary,
                 rank_summary)
dir.create(dirname(summary_path), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(summary, summary_path, row.names = FALSE)
summary_stem <- tools::file_path_sans_ext(basename(summary_path))
summary_suffix <- sub("^summary", "", summary_stem)
diagnostics_path <- file.path(
  dirname(summary_path), paste0("fit_diagnostics", summary_suffix, ".csv")
)
utils::write.csv(
  ntc_lmm[, c("fold", "outer_iterations", "outer_converged", "susie_converged")],
  diagnostics_path,
  row.names = FALSE
)

cat("Wrote raw figure to", normalizePath(figure_path), "\n")
cat("Wrote summary to", normalizePath(summary_path), "\n")
cat("Held-out susieLMM convergence:", sum(ntc_lmm$susie_converged), "/",
    nrow(ntc_lmm), "inner fits;", sum(ntc_lmm$outer_converged), "/",
    nrow(ntc_lmm), "outer fits\n")
