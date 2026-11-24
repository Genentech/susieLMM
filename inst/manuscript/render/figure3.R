#!/usr/bin/env Rscript
# Replot the adopted five-method comparison from condition-level aggregates.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
suppressPackageStartupMessages(library(ggplot2))
script <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)))
script_dir <- dirname(script)
output_dir <- normalizePath(args[1])
results <- read.csv(file.path(script_dir, 'inputs/figure3/summary.csv'))
required_columns <- c('nuisance_probability', 'effect_profile', 'sigma_g2', 'method',
                      'mean_power', 'sd_power', 'mean_fdr', 'sd_fdr')
source(file.path(script_dir, '../simulations/figure3/pc_comparison/plot.R'))
for (ext in c('pdf','png')) {
  stopifnot(file.rename(file.path(output_dir,paste0('Figure3_with_PC_SuSiE.',ext)),
                        file.path(output_dir,paste0('Figure3.',ext))))
}
