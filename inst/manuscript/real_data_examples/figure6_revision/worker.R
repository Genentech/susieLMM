#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE)
stopifnot(length(args)>=3L)
task <- as.integer(args[1]); dat <- readRDS(args[2]); out <- args[3]
suppressPackageStartupMessages({library(susieR);library(susieLMM)})
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/helpers.R")
stopifnot(as.character(packageVersion("susieR"))=="0.16.6",
          as.character(packageVersion("susieLMM"))=="0.0.18")
fit_lmm <- cached_lmm(dat)
X <- dat$X
run_susie <- function(y,standardize=FALSE) {
  run <- capture_run(susieR::susie(X,y,L=20,standardize=standardize,max_iter=1000,verbose=FALSE))
  summarize_fit(run,FALSE,colnames(X))
}
run_lmm <- function(y,standardize=FALSE) {
  run <- capture_run(fit_lmm(X,y,dat$Sigma,L=20,standardize=standardize,
                    max_outer_iter=100,final_max_iter=1000,diagnostics=FALSE,verbose=FALSE))
  summarize_fit(run,TRUE,colnames(X))
}
models <- list()
specs <- list(susie_mean=c("Y_centered","susie","FALSE"),
              lmm_mean=c("Y_centered","lmm","FALSE"),
              susie_pc=c("Y_pc","susie","FALSE"))
for(name in names(specs)) {
  message("Fitting ",task," ",dat$responses[task]," ",name)
  s <- specs[[name]]
  y <- dat[[s[1]]][,task]
  models[[name]] <- if(grepl("lmm",s[2]))run_lmm(y,as.logical(s[3])) else run_susie(y,as.logical(s[3]))
  message("Completed in ",models[[name]]$elapsed," seconds; CS=",length(models[[name]]$cs))
}
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(list(task=task,response=dat$responses[task],models=models),
        file.path(out,sprintf("fit_%04d.rds",task)))
