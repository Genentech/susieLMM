#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(4L, 5L)) {
  stop(paste(
    "Usage: aggregate_official.R <existing-mapping-csv> <official-result-rds>",
    "<summary-output-dir> <candidate-figure-pdf> [combined-figure-pdf]"
  ))
}

mapping_path <- normalizePath(args[[1]], mustWork = TRUE)
official_path <- normalizePath(args[[2]], mustWork = TRUE)
summary_dir <- args[[3]]
figure_path <- args[[4]]
combined_figure_path <- if (length(args) == 5L) args[[5]] else ""

suppressPackageStartupMessages(library(ggplot2))

mapping <- read.csv(mapping_path, check.names = FALSE, stringsAsFactors = FALSE)
official <- readRDS(official_path)
expected_raw_scope <- Sys.getenv(
  "CHEM_EXPECTED_RAW_SCOPE",
  "SCTransform on the full sci-Plex object before gene intersection"
)
if (!"response_name" %in% names(mapping)) {
  stop("The mapping table does not contain response_name keys.")
}
if (!identical(official$response_names, rownames(official$group_results))) {
  stop("Official response keys and group-result row names do not match.")
}
mapping_to_official <- match(mapping$response_name, official$response_names)
if (anyNA(mapping_to_official) || anyDuplicated(mapping$response_name) ||
    nrow(mapping) != length(official$response_names)) {
  stop("Mapping-table response keys do not uniquely match the official pipeline.")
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

official_assignment <- official$group_results[
  mapping_to_official,
  "all_credible_sets.rna_fingerprinting"
]
mapping[["RNA Fingerprinting (official)"]] <- vapply(
  official_assignment,
  format_assignment,
  character(1)
)

extract_genes <- function(x) {
  if (is.na(x) || x == "") {
    return(character())
  }
  unique(regmatches(x, gregexpr("[A-Za-z0-9.-]+", x))[[1]])
}

extract_target_tokens <- function(x) {
  if (is.na(x) || x == "") {
    return(character())
  }
  unique(tolower(trimws(strsplit(x, ",", fixed = TRUE)[[1]])))
}
if (!length(intersect(
  extract_target_tokens("HDAC"),
  extract_target_tokens("EGFR,HDAC,HER2")
))) {
  stop("Composite target annotations are not being parsed as target sets.")
}

score_method <- function(method_name) {
  associations <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(i) {
    genes <- extract_genes(mapping[[method_name]][i])
    if (!length(genes)) {
      return(NULL)
    }
    data.frame(
      Drug = trimws(mapping$Drug[i]),
      gene = genes,
      target = mapping$target[i],
      pathway = mapping$pathway[i],
      stringsAsFactors = FALSE
    )
  }))
  if (is.null(associations)) {
    associations <- data.frame(
      Drug = character(), gene = character(), target = character(),
      pathway = character()
    )
  }
  associations <- unique(associations)
  pair_rows <- lapply(split(associations, associations$gene), function(gene_data) {
    if (nrow(gene_data) < 2L) {
      return(NULL)
    }
    pair_index <- t(utils::combn(seq_len(nrow(gene_data)), 2L))
    data.frame(
      gene = gene_data$gene[pair_index[, 1]],
      drug_1 = gene_data$Drug[pair_index[, 1]],
      drug_2 = gene_data$Drug[pair_index[, 2]],
      target_1 = gene_data$target[pair_index[, 1]],
      target_2 = gene_data$target[pair_index[, 2]],
      same_target = gene_data$target[pair_index[, 1]] ==
        gene_data$target[pair_index[, 2]],
      stringsAsFactors = FALSE
    )
  })
  pairs <- do.call(rbind, pair_rows)
  if (is.null(pairs)) {
    pairs <- data.frame(same_target = logical())
  }
  if (anyNA(pairs$same_target)) {
    stop("Missing target annotations for ", method_name, ".")
  }
  list(
    summary = data.frame(
      method = method_name,
      drugs_mapped = length(unique(mapping$Drug[mapping[[method_name]] != ""])),
      drug_dose_pairs_mapped = sum(mapping[[method_name]] != ""),
      collapsed_drug_gene_associations = nrow(associations),
      shared_gene_drug_pairs = nrow(pairs),
      same_target_pairs = sum(pairs$same_target),
      target_concordance = if (nrow(pairs)) mean(pairs$same_target) else NA_real_,
      stringsAsFactors = FALSE
    ),
    associations = associations,
    pairs = pairs
  )
}

methods <- c(
  "SuSiE (raw)",
  "RNA Fingerprinting (official)",
  "susieLMM (raw)"
)
scores <- lapply(methods, score_method)
names(scores) <- methods
summary <- do.call(rbind, lapply(scores, `[[`, "summary"))

raw <- summary[summary$method == "SuSiE (raw)", ]
lmm <- summary[summary$method == "susieLMM (raw)", ]
if (!"raw_preprocessing_scope" %in% names(mapping)) {
  if (raw$same_target_pairs != 710L || raw$shared_gene_drug_pairs != 5149L ||
      lmm$same_target_pairs != 626L || lmm$shared_gene_drug_pairs != 1666L) {
    stop("The checked-in raw-method concordance benchmarks were not reproduced.")
  }
} else {
  preprocessing_scope <- unique(mapping$raw_preprocessing_scope)
  if (!identical(preprocessing_scope, expected_raw_scope)) {
    stop("Unexpected raw-method preprocessing scope: ",
         paste(preprocessing_scope, collapse = ", "))
  }
}

known_target_map <- c(
  "Dasatinib" = "BCR",
  "Bosutinib (SKI-606)" = "BCR",
  "Nilotinib (AMN-107)" = "BCR",
  "Flavopiridol HCl" = "CDK9",
  "GSK-LSD1 2HCl" = "KDM1A"
)
known_index <- which(trimws(mapping$Drug) %in% names(known_target_map))
positive_controls <- mapping[
  known_index,
  c("response_name", "Drug", "Dose (nM)"),
  drop = FALSE
]
positive_controls$target_gene <- unname(
  known_target_map[trimws(positive_controls$Drug)]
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

official_control_column <-
  "rna_fingerprinting_official__target_in_cs"
required_controls <- c(
  "Dasatinib_100" = "BCR",
  "Flavopiridol HCl_10" = "CDK9",
  "GSK-LSD1 2HCl_10" = "KDM1A"
)
required_rows <- match(names(required_controls), positive_controls$response_name)
control_validation <- data.frame(
  response_name = names(required_controls),
  expected_target = unname(required_controls),
  recovered = ifelse(
    is.na(required_rows),
    FALSE,
    positive_controls[[official_control_column]][required_rows]
  ),
  stringsAsFactors = FALSE
)

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(
  mapping,
  file.path(summary_dir, "all_drug_mappings_three_methods.csv"),
  row.names = FALSE
)
write.csv(
  summary,
  file.path(summary_dir, "concordance_summary_three_methods.csv"),
  row.names = FALSE
)
write.csv(
  positive_controls,
  file.path(summary_dir, "positive_control_calls.csv"),
  row.names = FALSE
)
write.csv(
  control_validation,
  file.path(summary_dir, "required_control_validation.csv"),
  row.names = FALSE
)
for (method in methods) {
  safe_name <- gsub("[^A-Za-z0-9]+", "_", tolower(method))
  write.csv(
    scores[[method]]$associations,
    file.path(summary_dir, paste0(safe_name, "_collapsed_associations.csv")),
    row.names = FALSE
  )
}

if (!all(control_validation$recovered)) {
  warning(
    "The official pipeline did not reproduce all three named paper controls. ",
    "The candidate figure describes the released current pipeline, but should ",
    "not be described as an exact paper-result reproduction."
  )
}

drug_annotations <- unique(mapping[c("Drug", "target", "pathway")])
annotation_counts <- table(trimws(drug_annotations$Drug))
if (any(annotation_counts != 1L)) {
  stop("Target or pathway annotations vary across doses for at least one drug.")
}
drug_annotations$Drug <- trimws(drug_annotations$Drug)
drug_names <- sort(drug_annotations$Drug)
drug_annotations <- drug_annotations[
  match(drug_names, drug_annotations$Drug),
  ,
  drop = FALSE
]
drug_target_tokens <- stats::setNames(
  lapply(drug_annotations$target, extract_target_tokens),
  drug_annotations$Drug
)
drug_pair_index <- t(utils::combn(seq_along(drug_names), 2L))
drug_pairs <- data.frame(
  drug_1 = drug_names[drug_pair_index[, 1]],
  drug_2 = drug_names[drug_pair_index[, 2]],
  stringsAsFactors = FALSE
)
drug_pairs$shared_target <- mapply(
  function(drug_1, drug_2) {
    length(intersect(drug_target_tokens[[drug_1]], drug_target_tokens[[drug_2]])) > 0L
  },
  drug_pairs$drug_1,
  drug_pairs$drug_2
)

average_precision_tied <- function(truth, score) {
  n_positive <- sum(truth)
  if (!n_positive) {
    return(NA_real_)
  }
  thresholds <- sort(unique(score), decreasing = TRUE)
  previous_recall <- 0
  average_precision <- 0
  for (threshold in thresholds) {
    selected <- score >= threshold
    true_positive <- sum(truth[selected])
    recall <- true_positive / n_positive
    precision <- true_positive / sum(selected)
    average_precision <- average_precision +
      (recall - previous_recall) * precision
    previous_recall <- recall
  }
  average_precision
}

score_drug_pair_retrieval <- function(method_name) {
  associations <- scores[[method_name]]$associations
  gene_sets <- split(associations$gene, associations$Drug)
  gene_sets <- lapply(gene_sets, unique)
  gene_sets <- lapply(drug_names, function(drug) {
    genes <- gene_sets[[drug]]
    if (is.null(genes)) character() else genes
  })
  names(gene_sets) <- drug_names
  shared_gene_count <- mapply(
    function(drug_1, drug_2) {
      length(intersect(gene_sets[[drug_1]], gene_sets[[drug_2]]))
    },
    drug_pairs$drug_1,
    drug_pairs$drug_2
  )
  union_gene_count <- mapply(
    function(drug_1, drug_2) {
      length(union(gene_sets[[drug_1]], gene_sets[[drug_2]]))
    },
    drug_pairs$drug_1,
    drug_pairs$drug_2
  )
  predicted <- shared_gene_count > 0L
  true_positive <- sum(predicted & drug_pairs$shared_target)
  predicted_positive <- sum(predicted)
  annotated_positive <- sum(drug_pairs$shared_target)
  precision <- if (predicted_positive) true_positive / predicted_positive else 0
  recall <- if (annotated_positive) true_positive / annotated_positive else 0
  jaccard <- ifelse(union_gene_count > 0L,
                    shared_gene_count / union_gene_count, 0)
  data.frame(
    method = method_name,
    drugs_mapped = sum(lengths(gene_sets) > 0L),
    all_drug_pairs = nrow(drug_pairs),
    annotated_positive_pairs = annotated_positive,
    predicted_positive_pairs = predicted_positive,
    true_positive_pairs = true_positive,
    precision = precision,
    recall = recall,
    f1 = if (precision + recall) {
      2 * precision * recall / (precision + recall)
    } else {
      0
    },
    average_precision = average_precision_tied(
      drug_pairs$shared_target,
      jaccard
    ),
    stringsAsFactors = FALSE
  )
}

retrieval_summary <- do.call(rbind, lapply(methods, score_drug_pair_retrieval))
retrieval_summary$method <- factor(retrieval_summary$method, levels = methods)
write.csv(
  retrieval_summary,
  file.path(summary_dir, "drug_pair_target_retrieval_three_methods.csv"),
  row.names = FALSE
)

method_colors <- c(
    "SuSiE (raw)" = "#e66101",
    "RNA Fingerprinting (official)" = "#1b9e77",
    "susieLMM (raw)" = "#1f78b4"
)
retrieval_summary$point_label <- sprintf(
  "%s\n%d drugs | AP %.1f%%",
  c("SuSiE", "RNA Fingerprinting", "susieLMM"),
  retrieval_summary$drugs_mapped,
  100 * retrieval_summary$average_precision
)
retrieval_summary$label_hjust <- c(1.04, -0.04, -0.04)
retrieval_summary$label_vjust <- c(-0.25, 0.5, 0.5)
target_pair_base_rate <- mean(drug_pairs$shared_target)

p <- ggplot(
  retrieval_summary,
  aes(x = recall, y = precision, color = method)
) +
  geom_hline(
    yintercept = target_pair_base_rate,
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.45
  ) +
  annotate(
    "text",
    x = 0.355,
    y = target_pair_base_rate,
    label = sprintf("%.1f%% target-pair base rate", 100 * target_pair_base_rate),
    hjust = 1,
    vjust = -0.45,
    size = 2.7,
    color = "grey45"
  ) +
  geom_point(size = 4, show.legend = FALSE) +
  geom_text(
    aes(
      label = point_label,
      hjust = label_hjust,
      vjust = label_vjust
    ),
    size = 3.3,
    lineheight = 0.92,
    show.legend = FALSE
  ) +
  scale_color_manual(values = method_colors) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0.12, 0.36),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0.04, 0.52),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    x = "Recall of target-overlapping drug pairs",
    y = "Precision among gene-overlapping drug pairs"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.margin = margin(8, 18, 8, 8))

dose_levels <- c("10", "100", "1000", "10000")
yield_by_dose <- do.call(rbind, lapply(methods, function(method) {
  dose <- factor(as.character(mapping[["Dose (nM)"]]), levels = dose_levels)
  mapped <- mapping[[method]] != ""
  totals <- table(dose)
  mapped_counts <- table(factor(dose[mapped], levels = dose_levels))
  data.frame(
    method = method,
    dose = factor(dose_levels, levels = dose_levels),
    mapped = as.integer(mapped_counts),
    total = as.integer(totals),
    fraction_mapped = as.integer(mapped_counts) / as.integer(totals),
    stringsAsFactors = FALSE
  )
}))
yield_by_dose$method <- factor(yield_by_dose$method, levels = methods)

p_b_three <- ggplot(
  yield_by_dose,
  aes(x = dose, y = fraction_mapped, color = method, group = method)
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.3) +
  scale_color_manual(
    values = c(
      "SuSiE (raw)" = "#e66101",
      "RNA Fingerprinting (official)" = "#1b9e77",
      "susieLMM (raw)" = "#1f78b4"
    ),
    labels = c("SuSiE", "RNA Fingerprinting", "susieLMM")
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(0.1, 1.10 * max(yield_by_dose$fraction_mapped))),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(x = "Dose (nM)", y = "Drug-dose pairs mapped", color = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")

classify_raw_disagreement <- function(lmm, susie) {
  ifelse(
    lmm == "" & susie == "", "No discovery",
    ifelse(
      lmm != "" & susie == "", "susieLMM only",
      ifelse(
        lmm == "" & susie != "", "SuSiE only",
        ifelse(lmm == susie, "Same credible sets", "Different credible sets")
      )
    )
  )
}

outcome_levels <- c(
  "No discovery", "Same credible sets", "Different credible sets",
  "SuSiE only", "susieLMM only"
)
raw_outcomes <- factor(
  classify_raw_disagreement(
    mapping[["susieLMM (raw)"]],
    mapping[["SuSiE (raw)"]]
  ),
  levels = outcome_levels
)
raw_doses <- factor(as.character(mapping[["Dose (nM)"]]), levels = dose_levels)
raw_outcomes_by_dose <- as.data.frame(
  table(dose = raw_doses, outcome = raw_outcomes),
  stringsAsFactors = FALSE
)
names(raw_outcomes_by_dose)[3] <- "n"
raw_outcomes_by_dose$fraction <- ave(
  raw_outcomes_by_dose$n,
  raw_outcomes_by_dose$dose,
  FUN = function(x) x / sum(x)
)
plotted_outcomes <- outcome_levels[-1]
raw_outcomes_by_dose <- raw_outcomes_by_dose[
  raw_outcomes_by_dose$outcome %in% plotted_outcomes,
  , drop = FALSE
]
raw_outcomes_by_dose$outcome <- factor(
  raw_outcomes_by_dose$outcome,
  levels = plotted_outcomes
)

p_b_disagreement <- ggplot(
  raw_outcomes_by_dose,
  aes(x = dose, y = fraction, fill = outcome)
) +
  geom_col(
    position = position_dodge2(width = 0.78, preserve = "single"),
    width = 0.68,
    color = "white",
    linewidth = 0.15
  ) +
  geom_text(
    aes(label = n),
    position = position_dodge2(width = 0.78, preserve = "single"),
    vjust = -0.35,
    size = 2.6,
    show.legend = FALSE
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, max(0.1, 1.22 * max(raw_outcomes_by_dose$fraction))),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(
    values = c(
      "Same credible sets" = "#3a923a",
      "Different credible sets" = "#7b3294",
      "SuSiE only" = "#e66101",
      "susieLMM only" = "#1f78b4"
    ),
    drop = FALSE
  ) +
  labs(x = "Dose (nM)", y = "Drug-dose pairs", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 8.5),
    legend.key.size = grid::unit(0.35, "cm"),
    legend.spacing.x = grid::unit(0.12, "cm")
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

fixed_genes <- c("TRA2B", "POLRMT", "TSEN2", "ATRIP", "MRPS14",
                 "BAP1", "SUDS3")
recurrent_counts <- do.call(rbind, lapply(methods, function(method) {
  occurrences <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(i) {
    genes <- extract_genes(mapping[[method]][i])
    if (!length(genes)) return(NULL)
    data.frame(response_name = mapping$response_name[i], gene = genes,
               stringsAsFactors = FALSE)
  }))
  counts <- if (is.null(occurrences)) integer() else table(occurrences$gene)
  count_values <- stats::setNames(integer(length(fixed_genes)), fixed_genes)
  count_values[intersect(names(counts), fixed_genes)] <-
    as.integer(counts[intersect(names(counts), fixed_genes)])
  data.frame(
    method = method,
    gene = fixed_genes,
    n_drug_dose_pairs = unname(count_values),
    stringsAsFactors = FALSE
  )
}))
recurrent_counts$n_drug_dose_pairs[is.na(recurrent_counts$n_drug_dose_pairs)] <- 0L
recurrent_counts$method <- factor(recurrent_counts$method, levels = methods)
recurrent_counts$group <- ifelse(
  recurrent_counts$gene %in% fixed_genes[1:5],
  "Broad cross-pathway recurrent examples",
  "HDAC-associated recurrent examples"
)
recurrent_counts$group <- factor(
  recurrent_counts$group,
  levels = c(
    "Broad cross-pathway recurrent examples",
    "HDAC-associated recurrent examples"
  )
)
recurrent_counts$gene <- factor(recurrent_counts$gene, levels = rev(fixed_genes))

p_c_three <- ggplot(
  recurrent_counts,
  aes(x = n_drug_dose_pairs, y = gene, fill = method)
) +
  geom_col(position = position_dodge2(width = 0.84, preserve = "single"),
           width = 0.76) +
  geom_text(
    aes(label = n_drug_dose_pairs),
    position = position_dodge2(width = 0.84, preserve = "single"),
    hjust = -0.18,
    size = 2.7,
    show.legend = FALSE
  ) +
  facet_wrap(
    vars(group),
    ncol = 1,
    scales = "free_y",
    strip.position = "top"
  ) +
  scale_fill_manual(
    values = c(
      "SuSiE (raw)" = "#e66101",
      "RNA Fingerprinting (official)" = "#1b9e77",
      "susieLMM (raw)" = "#1f78b4"
    ),
    labels = c("SuSiE", "RNA Fingerprinting", "susieLMM")
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Drug-dose pairs with gene in a credible set", y = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.985, 0.025),
    legend.justification = c(1, 0),
    legend.direction = "vertical",
    legend.text = element_text(size = 7.5),
    legend.key.size = grid::unit(0.30, "cm"),
    legend.spacing.y = grid::unit(0.04, "cm"),
    legend.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(
      size = 8.5,
      face = "bold"
    ),
    panel.spacing.y = grid::unit(0.7, "lines")
  )

dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)
ggsave(figure_path, plot = p, width = 7.3, height = 4.9)
figure_stem <- sub("[.]pdf$", "", figure_path, ignore.case = TRUE)
panel_b_three_path <- paste0(figure_stem, "_panelB_yield_by_dose.pdf")
panel_c_three_path <- paste0(figure_stem, "_panelC_recurrent_genes.pdf")
ggsave(panel_b_three_path, plot = p_b_three, width = 6.8, height = 4.2)
ggsave(panel_c_three_path, plot = p_c_three, width = 7.2, height = 4.8)
if (grepl("[.]pdf$", figure_path, ignore.case = TRUE)) {
  ggsave(
    sub("[.]pdf$", ".png", figure_path, ignore.case = TRUE),
    plot = p,
    width = 7.3,
    height = 4.9,
    dpi = 300
  )
  ggsave(
    sub("[.]pdf$", ".png", panel_b_three_path, ignore.case = TRUE),
    plot = p_b_three,
    width = 6.8,
    height = 4.2,
    dpi = 300
  )
  ggsave(
    sub("[.]pdf$", ".png", panel_c_three_path, ignore.case = TRUE),
    plot = p_c_three,
    width = 7.2,
    height = 4.8,
    dpi = 300
  )
}

if (nzchar(combined_figure_path)) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("The patchwork package is required to create the combined Figure 6.")
  }

  p_a_combined <- p +
    labs(
      x = "Target-pair recall",
      y = "Target-pair precision",
      tag = "A"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.margin = margin(7, 14, 6, 6),
      plot.tag = element_text(face = "bold", size = 15)
    )

  p_b_combined <- p_b_disagreement +
    labs(tag = "B") +
    theme(
      legend.position = "top",
      legend.text = element_text(size = 8.5),
      legend.key.width = grid::unit(0.75, "cm"),
      plot.tag = element_text(face = "bold", size = 15)
    )
  p_c_combined <- p_c_three +
    labs(tag = "C") +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.985, 0.025),
      legend.justification = c(1, 0),
      legend.direction = "vertical",
      legend.text = element_text(size = 7.5),
      legend.key.size = grid::unit(0.30, "cm"),
      legend.spacing.y = grid::unit(0.04, "cm"),
      plot.tag = element_text(face = "bold", size = 15)
    )

  top_row <- patchwork::wrap_plots(
    p_a_combined,
    p_b_combined,
    nrow = 1,
    widths = c(1.05, 1.35)
  )
  figure6 <- patchwork::wrap_plots(
    top_row,
    p_c_combined,
    ncol = 1,
    heights = c(0.88, 1.12)
  )

  dir.create(dirname(combined_figure_path), recursive = TRUE, showWarnings = FALSE)
  ggsave(combined_figure_path, plot = figure6, width = 8, height = 8.2)
  if (grepl("[.]pdf$", combined_figure_path, ignore.case = TRUE)) {
    ggsave(
      sub("[.]pdf$", ".png", combined_figure_path, ignore.case = TRUE),
      plot = figure6,
      width = 8,
      height = 8.2,
      dpi = 300
    )
  }
}

write.csv(yield_by_dose, file.path(summary_dir, "three_method_yield_by_dose.csv"),
          row.names = FALSE)
write.csv(
  raw_outcomes_by_dose,
  file.path(summary_dir, "raw_method_outcomes_by_dose.csv"),
  row.names = FALSE
)
write.csv(recurrent_counts, file.path(summary_dir, "three_method_recurrent_genes.csv"),
          row.names = FALSE)

report <- c(
  "# Official RNA Fingerprinting chemical-screen comparison",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  paste0("RNA Fingerprinting source commit: `",
         official$provenance$rna_fingerprinting_commit, "`"),
  paste0("RNA Fingerprinting Data source commit: `",
         official$provenance$rna_fingerprinting_data_commit, "`"),
  paste0("Official-wrapper elapsed seconds: ",
         signif(official$provenance$elapsed_seconds, 5)),
  paste0("Released-wrapper candidate cap: top = ",
         official$parameters$fingerprint_top),
  if ("raw_preprocessing_scope" %in% names(mapping)) {
    paste0("Raw-method preprocessing: ", unique(mapping$raw_preprocessing_scope))
  } else {
    "Raw-method preprocessing: restricted-gene SCT (original manuscript analysis)"
  },
  paste0(
    "Full SCT genes / shared dictionary genes / fingerprints / responses: ",
    official$validation$n_sct_features, " / ",
    official$validation$n_shared_features, " / ",
    official$validation$n_fingerprints, " / ",
    official$validation$n_treated_groups
  ),
  paste0("Package versions: ", paste(
    names(official$provenance$package_versions),
    official$provenance$package_versions,
    sep = "=",
    collapse = "; "
  )),
  "",
  "## Legacy exact-string concordance",
  "",
  "```",
  capture.output(print(summary, row.names = FALSE)),
  "```",
  "",
  "## All-drug-pair target retrieval",
  "",
  "```",
  capture.output(print(retrieval_summary, row.names = FALSE)),
  "```",
  "",
  "## Named controls from the RNA Fingerprinting paper",
  "",
  "```",
  capture.output(print(control_validation, row.names = FALSE)),
  "```"
)
writeLines(report, file.path(summary_dir, "OFFICIAL_RESULTS.md"))

print(summary, row.names = FALSE)
print(control_validation, row.names = FALSE)
cat("Wrote ", normalizePath(figure_path), "\n", sep = "")
