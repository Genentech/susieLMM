#!/usr/bin/env Rscript
# Metadata and column-scale audit only; execute inside Slurm.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages({library(susieR); library(susieLMM)})
dat <- readRDS(args[[1]])
sd_x <- apply(dat$X, 2, sd)
output <- c(
  paste("susieR version:", packageVersion("susieR")),
  paste("susieLMM version:", packageVersion("susieLMM")),
  paste("SuSiE standardize default:", formals(susieR::susie)$standardize),
  paste("susieLMM standardize default:", formals(susieLMM::susieLMM)$standardize),
  "Dictionary-column SD quantiles (0, 25, 50, 75, 100%):",
  capture.output(print(quantile(sd_x))),
  paste("Columns with SD differing from 1 by > 1e-6:", sum(abs(sd_x - 1) > 1e-6)),
  paste("Covariance shrinkage intensity:", attr(dat$Sigma, "lambda")),
  paste("Response cell-count quantiles:", paste(quantile(dat$validation$group_sizes), collapse=", "))
)
writeLines(output, args[[2]])
cat(paste(output, collapse="\n"), "\n")
