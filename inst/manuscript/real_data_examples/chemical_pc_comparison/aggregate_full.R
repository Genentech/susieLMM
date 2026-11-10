#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(paste(
    "Usage: aggregate_full.R <three-method-mapping-csv> <full-pipeline-rds>",
    "<summary-output-dir> <candidate-figure-pdf>"
  ))
}

mapping_path <- normalizePath(args[[1]], mustWork = TRUE)
full_path <- normalizePath(args[[2]], mustWork = TRUE)
summary_dir <- args[[3]]
figure_path <- args[[4]]

suppressPackageStartupMessages(library(ggplot2))

mapping <- read.csv(mapping_path, check.names = FALSE, stringsAsFactors = FALSE)
full <- readRDS(full_path)
if (!identical(full$response_names, names(full$output$full_assignment))) {
  stop("Full-pipeline response names and assignments do not match.")
}
if (length(full$response_names) != nrow(mapping)) {
  stop("Full-pipeline response count does not match the mapping table.")
}
if (!"response_name" %in% names(mapping)) {
  stop("The mapping table does not contain response_name keys.")
}
mapping_to_full <- match(mapping$response_name, full$response_names)
if (anyNA(mapping_to_full) || anyDuplicated(mapping$response_name)) {
  stop("Mapping-table response keys do not uniquely match the full pipeline.")
}

format_assignment <- function(x) {
  if (is.na(x) || x == "unassigned" || x == "") {
    return("")
  }
  sets <- strsplit(x, ";", fixed = TRUE)[[1]]
  sets <- vapply(sets, function(set) {
    genes <- sort(strsplit(set, ",", fixed = TRUE)[[1]])
    paste0("(", paste(genes, collapse = " | "), ")")
  }, character(1))
  paste(sets, collapse = "; ")
}

mapping[["RNA Fingerprinting (full)"]] <- vapply(
  full$output$full_assignment[mapping_to_full],
  format_assignment,
  character(1)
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
known_index <- which(trimws(mapping$Drug) %in% names(known_target_map))
positive_controls <- mapping[known_index, c("Drug", "Dose (nM)"), drop = FALSE]
positive_controls$target_gene <- unname(known_target_map[trimws(positive_controls$Drug)])
methods <- c(
  "SuSiE (raw)",
  "SuSiE (30-control-PC residual)",
  "RNA Fingerprinting (full)",
  "susieLMM (raw)"
)
for (method in methods) {
  output_name <- paste0(
    gsub("[^A-Za-z0-9]+", "_", tolower(method)),
    "_target_in_cs"
  )
  positive_controls[[output_name]] <- mapply(
    function(discoveries, gene) gene %in% extract_genes(discoveries),
    mapping[[method]][known_index],
    positive_controls$target_gene
  )
}

score_method <- function(method_name) {
  associations <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(i) {
    genes <- extract_genes(mapping[[method_name]][i])
    if (!length(genes)) {
      return(NULL)
    }
    data.frame(
      Drug = mapping$Drug[i],
      gene = genes,
      target = mapping$target[i],
      stringsAsFactors = FALSE
    )
  }))
  associations <- unique(associations)
  pair_rows <- lapply(split(associations, associations$gene), function(gene_data) {
    if (nrow(gene_data) < 2L) {
      return(NULL)
    }
    pair_index <- t(utils::combn(seq_len(nrow(gene_data)), 2L))
    data.frame(
      same_target = gene_data$target[pair_index[, 1]] ==
        gene_data$target[pair_index[, 2]]
    )
  })
  pairs <- do.call(rbind, pair_rows)
  if (is.null(pairs)) {
    pairs <- data.frame(same_target = logical())
  }
  if (anyNA(pairs$same_target)) {
    stop("Missing target annotations for ", method_name, ".")
  }
  data.frame(
    method = method_name,
    drugs_mapped = length(unique(mapping$Drug[mapping[[method_name]] != ""])),
    drug_dose_pairs_mapped = sum(mapping[[method_name]] != ""),
    collapsed_drug_gene_associations = nrow(associations),
    shared_gene_drug_pairs = nrow(pairs),
    same_target_pairs = sum(pairs$same_target),
    target_concordance = if (nrow(pairs)) mean(pairs$same_target) else NA_real_,
    stringsAsFactors = FALSE
  )
}

summary <- do.call(rbind, lapply(methods, score_method))

raw <- summary[summary$method == "SuSiE (raw)", ]
lmm <- summary[summary$method == "susieLMM (raw)", ]
if (raw$same_target_pairs != 710L || raw$shared_gene_drug_pairs != 5149L ||
    lmm$same_target_pairs != 626L || lmm$shared_gene_drug_pairs != 1666L) {
  stop("The current raw-method concordance benchmarks were not reproduced.")
}

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(mapping, file.path(summary_dir, "all_drug_mappings_with_full_pipeline.csv"), row.names = FALSE)
write.csv(summary, file.path(summary_dir, "full_concordance_summary.csv"), row.names = FALSE)
write.csv(
  positive_controls,
  file.path(summary_dir, "positive_control_calls_with_full_pipeline.csv"),
  row.names = FALSE
)

plot_data <- summary
plot_data$method <- factor(plot_data$method, levels = methods)
plot_data$label <- sprintf(
  "%.1f%%\n(%s/%s)",
  100 * plot_data$target_concordance,
  format(plot_data$same_target_pairs, big.mark = ","),
  format(plot_data$shared_gene_drug_pairs, big.mark = ",")
)
x_labels <- setNames(
  paste0(
    c(
      "SuSiE\nraw",
      "SuSiE\nPC residual",
      "RNA Fingerprinting\nfull",
      "susieLMM\nraw"
    ),
    "; ", plot_data$drugs_mapped, " drugs"
  ),
  methods
)
p <- ggplot(plot_data, aes(x = method, y = target_concordance, fill = method)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.25, size = 3.4, lineheight = 0.95) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(values = c(
    "SuSiE (raw)" = "#e66101",
    "SuSiE (30-control-PC residual)" = "#7570b3",
    "RNA Fingerprinting (full)" = "#1b9e77",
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
ggsave(figure_path, plot = p, width = 8.2, height = 4.9)
if (grepl("[.]pdf$", figure_path, ignore.case = TRUE)) {
  ggsave(sub("[.]pdf$", ".png", figure_path, ignore.case = TRUE),
        plot = p, width = 8.2, height = 4.9, dpi = 300)
}

report <- c(
  "# Full RNA Fingerprinting chemical-screen comparison",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  paste0("RNA Fingerprinting source commit: `", full$provenance$rna_fingerprinting_commit, "`"),
  paste0("Pipeline elapsed seconds: ", signif(full$provenance$elapsed_seconds, 5)),
  paste0("Maximum released/processed fingerprint difference: ",
         signif(full$validation$max_lambda_difference, 5)),
  paste0("Validated dimensions (genes x fingerprints x responses): ",
         full$validation$n_genes, " x ", full$validation$n_fingerprints, " x ",
         full$validation$n_responses),
  paste0("Package versions: ", paste(
    names(full$provenance$package_versions),
    full$provenance$package_versions,
    sep = "=",
    collapse = "; "
  )),
  "",
  paste(capture.output(print(summary, row.names = FALSE)), collapse = "\n")
)
writeLines(report, file.path(summary_dir, "FULL_RESULTS.md"))

print(summary, row.names = FALSE)
cat("Wrote ", normalizePath(figure_path), "\n", sep = "")
