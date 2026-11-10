#!/usr/bin/env Rscript

# 1. Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Error: Please provide task_id and outdir as arguments.")
}

task_id <- as.integer(args[1])
outdir <- args[2]
# task_id <- 2, 14, 16, 34, 35
# outdir <- "/scratch/site/u/chub9/RNAFingerprints"

# 2. Load required libraries
library(susieLMM)
library(susieR)
library(RNAFingerprinting)

# 3. Load the pre-saved data
data_path <- Sys.getenv("JOST_POSITIVE_DATA", "/projects/site/gred/crispr-stats/susieLMM/jost/jost_data.rds")
cat(sprintf("Task %d: Loading data from %s...\n", task_id, data_path))
dat <- readRDS(data_path)

X <- dat$X
Y_all <- dat$Y_all
Sigma <- dat$Sigma

# 4. Extract the specific cell for this job
# task_id corresponds to the column index in Y_all
cell_name <- colnames(Y_all)[task_id]
y_cell <- Y_all[, task_id]

cat(sprintf("Task %d: Running cell %s...\n", task_id, cell_name))

# 5. Run standard SuSiE
cat("Running standard SuSiE...\n")
fit_susie <- susieR::susie(X, y_cell, L = 20)

# 6. Run susieLMM
cat("Running susieLMM...\n")
fit_susieLMM <- susieLMM(X = X, y = y_cell, Sigma = Sigma, L = 20)$model

# 7. Extract the important metrics
results <- list(
  task_id      = task_id,
  cell_name    = cell_name,
  
  # Standard SuSiE results
  susie_pip    = fit_susie$pip,
  susie_cs     = fit_susie$sets$cs,
  
  # susieLMM results
  susieLMM_pip = fit_susieLMM$pip,
  susieLMM_cs  = fit_susieLMM$sets$cs
)


# 9. Save the output
out_file <- file.path(outdir, paste0("result_cell_", task_id, ".rds"))
saveRDS(results, file = out_file)

cat(sprintf("Task %d: Successfully saved results to %s\n", task_id, out_file))
