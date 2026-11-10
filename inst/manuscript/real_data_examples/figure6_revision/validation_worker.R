#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==3L)
task <- as.integer(args[1]);dat <- readRDS(args[2]);out <- args[3]
suppressPackageStartupMessages({library(susieR);library(susieLMM)})
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/helpers.R")
fast <- cached_lmm(dat)
unshrunk <- unshrunk_cache(dat)
fast_unshrunk <- cached_lmm(unshrunk)
models <- list()
for(method in c("SuSiE","PC-SuSiE","susieLMM","susieLMM (unshrunk)")) {
  y <- if(method=="PC-SuSiE") dat$Y_pc[,task] else dat$Y_centered[,task]
  message("Fitting validation ",task," ",method)
  lmm <- grepl("susieLMM",method)
  fn <- if(method=="susieLMM (unshrunk)")fast_unshrunk else fast
  sigma <- if(method=="susieLMM (unshrunk)")unshrunk$Sigma else dat$Sigma
  run <- if(lmm) capture_run(fn(dat$X,y,sigma,L=20,standardize=FALSE,
      final_max_iter=1000,diagnostics=FALSE,verbose=FALSE)) else
    capture_run(susieR::susie(dat$X,y,L=20,standardize=FALSE,max_iter=1000,verbose=FALSE))
  models[[method]] <- summarize_fit(run,lmm,colnames(dat$X))
}
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(list(task=task,meta=dat$meta[task,,drop=FALSE],truth=dat$truth[[task]],models=models),
        file.path(out,sprintf("fit_%04d.rds",task)))
