#!/usr/bin/env Rscript
# Original positive-cell ranking calculation used by Figure 5B.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==3L)
suppressPackageStartupMessages({library(dplyr);library(purrr);library(tidyr)})
dat <- readRDS(args[1]); X <- dat$X; cell_meta <- dat$cell_meta
results_dir <- args[2]
rds_files <- list.files(results_dir, pattern = "\\.rds$", full.names = TRUE)
cat("Found", length(rds_files), "result files. Aggregating...\n")

# Make sure colnames(X) is available to match the PIP vector names to the true_gene
perturbation_names <- colnames(X)

summarize_result <- function(file_path) {
  res <- readRDS(file_path)
  c_name <- res$cell_name

  # Look up ground truth for this cell
  c_meta <- cell_meta[cell_meta$cell_name == c_name, ]
  t_gene <- c_meta$true_gene
  is_ntc <- c_meta$is_ntc

  # Helper function to find the rank of the true gene
  get_rank <- function(pip_vec, target) {
    if (length(pip_vec) == 0) return(NA)
    # Ensure the pip vector is named using your design matrix columns
    names(pip_vec) <- perturbation_names
    # Sort descending
    sorted_names <- names(pip_vec)[order(pip_vec, decreasing = TRUE)]
    # Return the rank (index) of the true target
    return(which(sorted_names == target)[1])
  }

  data.frame(
    task_id            = res$task_id,
    cell_name          = c_name,
    max_pip_susie      = if (length(res$susie_pip) > 0) max(res$susie_pip) else NA,
    max_pip_susieLMM   = if (length(res$susieLMM_pip) > 0) max(res$susieLMM_pip) else NA,
    # Calculate rank only for actual perturbations
    rank_susie         = if(!is_ntc) get_rank(res$susie_pip, t_gene) else NA,
    rank_susieLMM      = if(!is_ntc) get_rank(res$susieLMM_pip, t_gene) else NA
  )
}

results_df <- map_dfr(rds_files, summarize_result) %>% arrange(task_id)
results_df <- cell_meta %>% left_join(results_df, by = "cell_name")
# Filter the data: Must be a true perturbation AND exist in the dictionary
valid_perturbations <- colnames(X)
power_data <- results_df %>%
  filter(!is_ntc) %>%
  filter(true_gene %in% valid_perturbations)

# Print a quick diagnostic to see how many valid cells we have left
cat("Evaluating power on", nrow(power_data), "valid perturbed cells.\n")

# Calculate Top-K accuracy for K = 1 to 200
max_k <- 200
top_k_acc <- data.frame(K = 1:max_k)

# Get the total number of features/perturbations for the random baseline probability
total_features <- length(valid_perturbations)

# Calculate the percentages for the methods and the random baseline
top_k_acc$SuSiE <- sapply(1:max_k, function(k) mean(power_data$rank_susie <= k, na.rm = TRUE))
top_k_acc$susieLMM <- sapply(1:max_k, function(k) mean(power_data$rank_susieLMM <= k, na.rm = TRUE))
stopifnot(nrow(power_data)==14025L,
          !anyNA(power_data$rank_susie), !anyNA(power_data$rank_susieLMM))
top_k_long <- pivot_longer(top_k_acc,cols=-K,names_to="Method",values_to="Accuracy")
top_k_long$n <- nrow(power_data)
write.csv(top_k_long,args[3],row.names=FALSE)
