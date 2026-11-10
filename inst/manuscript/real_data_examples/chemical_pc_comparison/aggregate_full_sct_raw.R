#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
  stop(paste(
    "Usage: aggregate_full_sct_raw.R <full-sct-result-root>",
    "<full-sct-data-rds> <base-mapping-csv> <summary-output-dir>",
    "<candidate-panel-b-pdf> <candidate-panel-c-pdf>"
  ))
}

result_root <- normalizePath(args[[1]], mustWork = TRUE)
data_path <- normalizePath(args[[2]], mustWork = TRUE)
base_mapping_path <- normalizePath(args[[3]], mustWork = TRUE)
summary_dir <- args[[4]]
panel_b_path <- args[[5]]
panel_c_path <- args[[6]]

suppressPackageStartupMessages(library(ggplot2))

expected_preprocessing <- Sys.getenv(
  "CHEM_EXPECTED_PREPROCESSING",
  "full-object SCT; raw pseudobulk response"
)
raw_preprocessing_scope <- Sys.getenv(
  "CHEM_RAW_PREPROCESSING_SCOPE",
  "SCTransform on the full sci-Plex object before gene intersection"
)
copy_prior_raw_methods <- !tolower(Sys.getenv(
  "CHEM_COPY_PRIOR_RAW_METHODS", "true"
)) %in% c("0", "false", "no")
susie_summary_label <- Sys.getenv(
  "CHEM_SUSIE_SUMMARY_LABEL", "SuSiE (raw; full-object SCT)"
)
lmm_summary_label <- Sys.getenv(
  "CHEM_LMM_SUMMARY_LABEL", "susieLMM (raw; full-object SCT)"
)
iteration_report <- Sys.getenv("CHEM_ITERATION_REPORT", "")

dat <- readRDS(data_path)
n_tasks <- ncol(dat$Y)
paths <- file.path(result_root, "results", sprintf("fit_%04d.rds", seq_len(n_tasks)))
missing_paths <- paths[!file.exists(paths)]
if (length(missing_paths)) {
  stop("Missing ", length(missing_paths), " result files; first: ", missing_paths[[1]])
}
records <- lapply(paths, readRDS)

task_ids <- vapply(records, `[[`, integer(1), "task_id")
response_names <- vapply(records, `[[`, character(1), "response_name")
preprocessing <- unique(vapply(records, `[[`, character(1), "preprocessing"))
versions <- unique(vapply(records, function(x) {
  paste(unname(x$package_versions), collapse = "/")
}, character(1)))
if (!identical(task_ids, seq_len(n_tasks)) ||
    !identical(response_names, colnames(dat$Y))) {
  stop("Full-SCT fit IDs or response names are incomplete or out of order.")
}
if (!identical(preprocessing, expected_preprocessing)) {
  stop("Unexpected preprocessing label: ", paste(preprocessing, collapse = ", "))
}
if (!identical(versions, "0.16.6/0.0.18")) {
  stop("Unexpected package versions: ", paste(versions, collapse = ", "))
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

susie_discoveries <- vapply(
  records,
  function(x) format_cs(x$susie$cs_genes),
  character(1)
)
lmm_discoveries <- vapply(
  records,
  function(x) format_cs(x$susieLMM$cs_genes),
  character(1)
)

mapping <- read.csv(base_mapping_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"response_name" %in% names(mapping) || anyDuplicated(mapping$response_name)) {
  stop("Base mapping must contain unique response_name keys.")
}
mapping_index <- match(mapping$response_name, response_names)
if (anyNA(mapping_index) || nrow(mapping) != n_tasks) {
  stop("Base mapping keys do not match all full-SCT fitted responses.")
}
if (copy_prior_raw_methods &&
    all(c("SuSiE (raw)", "susieLMM (raw)") %in% names(mapping))) {
  mapping[["SuSiE (restricted-gene SCT sensitivity)"]] <- mapping[["SuSiE (raw)"]]
  mapping[["susieLMM (restricted-gene SCT sensitivity)"]] <- mapping[["susieLMM (raw)"]]
}
mapping[["SuSiE (raw)"]] <- susie_discoveries[mapping_index]
mapping[["susieLMM (raw)"]] <- lmm_discoveries[mapping_index]
mapping$raw_preprocessing_scope <- raw_preprocessing_scope

extract_genes <- function(x) {
  if (is.na(x) || x == "") {
    return(character())
  }
  unique(regmatches(x, gregexpr("[A-Za-z0-9.-]+", x))[[1]])
}

score_method <- function(discovery_column, label) {
  associations <- do.call(rbind, lapply(seq_len(nrow(mapping)), function(i) {
    genes <- extract_genes(mapping[[discovery_column]][i])
    if (!length(genes)) {
      return(NULL)
    }
    data.frame(
      response_name = mapping$response_name[i],
      Drug = trimws(mapping$Drug[i]),
      `Dose (nM)` = mapping[["Dose (nM)"]][i],
      gene = genes,
      target = mapping$target[i],
      pathway = mapping$pathway[i],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }))
  if (is.null(associations)) {
    associations <- data.frame(
      response_name = character(), Drug = character(), `Dose (nM)` = numeric(),
      gene = character(), target = character(), pathway = character(),
      check.names = FALSE
    )
  }
  associations <- unique(associations)
  collapsed_associations <- unique(
    associations[, c("Drug", "gene", "target", "pathway"), drop = FALSE]
  )
  pair_rows <- lapply(
    split(collapsed_associations, collapsed_associations$gene),
    function(gene_data) {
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
    stop("Missing target annotations for ", label, ".")
  }
  list(
    summary = data.frame(
      method = label,
      drugs_mapped = length(unique(mapping$Drug[mapping[[discovery_column]] != ""])),
      drug_dose_pairs_mapped = sum(mapping[[discovery_column]] != ""),
      collapsed_drug_gene_associations = nrow(collapsed_associations),
      shared_gene_drug_pairs = nrow(pairs),
      same_target_pairs = sum(pairs$same_target),
      target_concordance = if (nrow(pairs)) mean(pairs$same_target) else NA_real_,
      stringsAsFactors = FALSE
    ),
    associations = associations,
    collapsed_associations = collapsed_associations
  )
}

scores <- list(
  full_sct_susie = score_method("SuSiE (raw)", susie_summary_label),
  full_sct_lmm = score_method("susieLMM (raw)", lmm_summary_label)
)
if (all(c(
  "SuSiE (restricted-gene SCT sensitivity)",
  "susieLMM (restricted-gene SCT sensitivity)"
) %in% names(mapping))) {
  scores$restricted_susie <- score_method(
    "SuSiE (restricted-gene SCT sensitivity)",
    "SuSiE (raw; restricted-gene SCT sensitivity)"
  )
  scores$restricted_lmm <- score_method(
    "susieLMM (restricted-gene SCT sensitivity)",
    "susieLMM (raw; restricted-gene SCT sensitivity)"
  )
}
summary <- do.call(rbind, lapply(scores, `[[`, "summary"))

diagnostics <- do.call(rbind, lapply(records, function(x) {
  data.frame(
    task_id = x$task_id,
    response_name = x$response_name,
    fit_max_iter = if (is.null(x$max_iter)) 100L else x$max_iter,
    susie_converged = x$susie$converged,
    susie_n_iter = x$susie$n_iter,
    susie_n_cs = x$susie$n_cs,
    susie_elapsed_seconds = x$susie$elapsed_seconds,
    susie_warnings = paste(x$susie$warnings, collapse = " | "),
    susieLMM_converged = x$susieLMM$converged,
    susieLMM_n_iter = x$susieLMM$n_iter,
    susieLMM_n_cs = x$susieLMM$n_cs,
    susieLMM_sigma2 = x$susieLMM$sigma2,
    susieLMM_sigma_g2 = x$susieLMM$sigma_g2,
    susieLMM_elapsed_seconds = x$susieLMM$elapsed_seconds,
    susieLMM_warnings = paste(x$susieLMM$warnings, collapse = " | "),
    stringsAsFactors = FALSE
  )
}))

classify_discovery <- function(lmm, susie) {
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
dose_levels <- c("10", "100", "1000", "10000")
outcomes <- factor(
  classify_discovery(mapping[["susieLMM (raw)"]], mapping[["SuSiE (raw)"]]),
  levels = outcome_levels
)
doses <- factor(as.character(mapping[["Dose (nM)"]]), levels = dose_levels)
outcome_by_dose <- as.data.frame(table(dose = doses, outcome = outcomes),
                                 stringsAsFactors = FALSE)
names(outcome_by_dose)[3] <- "n"
outcome_by_dose$frac <- ave(
  outcome_by_dose$n,
  outcome_by_dose$dose,
  FUN = function(x) x / sum(x)
)
plot_outcomes <- outcome_levels[-1]
outcome_by_dose <- outcome_by_dose[
  outcome_by_dose$outcome %in% plot_outcomes,
  , drop = FALSE
]
outcome_by_dose$outcome <- factor(outcome_by_dose$outcome, levels = plot_outcomes)

p_b <- ggplot(outcome_by_dose, aes(x = dose, y = frac, fill = outcome)) +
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
    limits = c(0, max(0.1, 1.22 * max(outcome_by_dose$frac))),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(values = c(
    "Same credible sets" = "#3a923a",
    "Different credible sets" = "#7b3294",
    "SuSiE only" = "#e66101",
    "susieLMM only" = "#1f78b4"
  ), drop = FALSE) +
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
                 "BAP1", "SUDS3", "BCR")
gene_counts <- do.call(rbind, lapply(c("full_sct_susie", "full_sct_lmm"), function(name) {
  model <- if (name == "full_sct_susie") "SuSiE" else "susieLMM"
  counts <- table(scores[[name]]$associations$gene)
  data.frame(
    Model = model,
    gene = names(counts),
    n_drug_dose_pairs = as.integer(counts),
    stringsAsFactors = FALSE
  )
}))
recurrence_all <- reshape(
  gene_counts,
  idvar = "gene",
  timevar = "Model",
  direction = "wide"
)
names(recurrence_all) <- sub("^n_drug_dose_pairs[.]", "", names(recurrence_all))
if (!"SuSiE" %in% names(recurrence_all)) recurrence_all$SuSiE <- 0L
if (!"susieLMM" %in% names(recurrence_all)) recurrence_all$susieLMM <- 0L
recurrence_all$SuSiE[is.na(recurrence_all$SuSiE)] <- 0L
recurrence_all$susieLMM[is.na(recurrence_all$susieLMM)] <- 0L
recurrence_all$delta_susie_minus_lmm <-
  recurrence_all$SuSiE - recurrence_all$susieLMM
recurrence_all <- recurrence_all[
  order(-recurrence_all$delta_susie_minus_lmm,
        -pmax(recurrence_all$SuSiE, recurrence_all$susieLMM),
        recurrence_all$gene),
  , drop = FALSE
]
recurrence <- merge(
  expand.grid(Model = c("SuSiE", "susieLMM"), gene = fixed_genes,
              stringsAsFactors = FALSE),
  gene_counts,
  by = c("Model", "gene"),
  all.x = TRUE
)
recurrence$n_drug_dose_pairs[is.na(recurrence$n_drug_dose_pairs)] <- 0L
recurrence$group <- ifelse(
  recurrence$gene %in% fixed_genes[1:5],
  "Candidate nonspecific\nrecurrent hits\nsuppressed by susieLMM",
  "Biologically plausible\nrecurrent hits\nretained by susieLMM"
)
recurrence$group <- factor(
  recurrence$group,
  levels = c(
    "Candidate nonspecific\nrecurrent hits\nsuppressed by susieLMM",
    "Biologically plausible\nrecurrent hits\nretained by susieLMM"
  )
)
recurrence$gene <- factor(recurrence$gene, levels = rev(fixed_genes))
recurrence$Model <- factor(recurrence$Model, levels = c("SuSiE", "susieLMM"))

p_c <- ggplot(recurrence, aes(x = n_drug_dose_pairs, y = gene, fill = Model)) +
  geom_col(position = position_dodge2(width = 0.8, preserve = "single"), width = 0.72) +
  geom_text(
    aes(label = n_drug_dose_pairs),
    position = position_dodge2(width = 0.8, preserve = "single"),
    hjust = -0.25,
    size = 3,
    show.legend = FALSE
  ) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = c("SuSiE" = "#e66101", "susieLMM" = "#1f78b4")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Drug-dose pairs with gene in a credible set", y = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "top",
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, hjust = 0.5, size = 9, face = "bold"),
    panel.spacing.y = grid::unit(0.7, "lines")
  )

dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(panel_b_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(panel_c_path), recursive = TRUE, showWarnings = FALSE)
write.csv(mapping, file.path(summary_dir, "all_drug_mappings_full_sct_raw.csv"), row.names = FALSE)
write.csv(summary, file.path(summary_dir, "raw_preprocessing_sensitivity.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(summary_dir, "full_sct_raw_fit_diagnostics.csv"), row.names = FALSE)
write.csv(outcome_by_dose, file.path(summary_dir, "full_sct_outcomes_by_dose.csv"), row.names = FALSE)
write.csv(recurrence, file.path(summary_dir, "full_sct_recurrent_genes.csv"), row.names = FALSE)
write.csv(recurrence_all, file.path(summary_dir, "full_sct_recurrent_genes_all.csv"), row.names = FALSE)

ggsave(panel_b_path, plot = p_b, width = 6.8, height = 4.2)
ggsave(panel_c_path, plot = p_c, width = 7.2, height = 4.8)
if (grepl("[.]pdf$", panel_b_path, ignore.case = TRUE)) {
  ggsave(sub("[.]pdf$", ".png", panel_b_path, ignore.case = TRUE),
        plot = p_b, width = 6.8, height = 4.2, dpi = 300)
}
if (grepl("[.]pdf$", panel_c_path, ignore.case = TRUE)) {
  ggsave(sub("[.]pdf$", ".png", panel_c_path, ignore.case = TRUE),
        plot = p_c, width = 7.2, height = 4.8, dpi = 300)
}

report <- c(
  "# Full-object-SCT raw-response comparison",
  "",
  paste0("Completed: ", format(Sys.time(), tz = "UTC"), " UTC"),
  paste0("Packages: `susieR ", strsplit(versions, "/", fixed = TRUE)[[1]][1],
         "`, `susieLMM ", strsplit(versions, "/", fixed = TRUE)[[1]][2], "`"),
  paste0("All SuSiE fits converged: ", all(diagnostics$susie_converged)),
  paste0("All susieLMM fits converged: ", all(diagnostics$susieLMM_converged)),
  if (nzchar(iteration_report)) iteration_report else paste0(
    "Higher-iteration targeted retries: ",
    sum(diagnostics$fit_max_iter > 100L)
  ),
  paste0("SuSiE fits with warnings: ", sum(nzchar(diagnostics$susie_warnings))),
  paste0("susieLMM fits with warnings: ", sum(nzchar(diagnostics$susieLMM_warnings))),
  "",
  paste0("Raw-method preprocessing: ", raw_preprocessing_scope),
  "",
  "```",
  capture.output(print(summary, row.names = FALSE)),
  "```"
)
writeLines(report, file.path(summary_dir, "FULL_SCT_RAW_RESULTS.md"))

print(summary, row.names = FALSE)
cat("Wrote ", normalizePath(summary_dir), "\n", sep = "")
