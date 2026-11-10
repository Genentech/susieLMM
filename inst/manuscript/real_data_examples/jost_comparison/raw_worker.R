#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
task <- if(length(args)) as.integer(args[1]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
suppressPackageStartupMessages(library(susieR))
chunk <- readRDS(file.path(root,"assets",sprintf("chunk_%04d.rds",task)))
asset <- readRDS(file.path(root,"assets",sprintf("model_%d.rds",chunk$rotation)))
X <- readRDS(file.path(root,"assets","X.rds"))
X_sq <- asset$X_tilde^2
stopifnot(identical(dim(X),dim(asset$X_tilde)))
limit <- as.integer(Sys.getenv("JOST_MAX_CELLS",nrow(chunk$meta)))
first <- as.integer(Sys.getenv("JOST_FIRST_CELL","1"))
for(j in seq.int(first,min(first+limit-1L,nrow(chunk$meta)))) {
  meta <- chunk$meta[j,]
  path <- file.path(root,"raw",sprintf("rotation_%d_cell_%05d.rds",meta$rotation,meta$cell_index))
  if(file.exists(path)) {
    previous <- readRDS(path)
    if(!identical(previous$cell_name,meta$cell_name) || length(previous$results)!=2L) stop("Invalid checkpoint ",path)
    if(all(vapply(previous$results,function(z) isTRUE(z$converged),logical(1)))) next
    message("Revisiting nonconverged checkpoint ",path)
  }
  message("Task ",task,": cell ",j,"/",nrow(chunk$meta)," role=",meta$evaluation_role)
  set.seed(20260912L+meta$cell_index)
  standard <- capture_fit(function() suppressMessages(susieR::susie(X,chunk$Y_raw[,j],L=20,max_iter=100)))
  standard_retry <- FALSE
  if(!isTRUE(standard$value$converged)) {
    first_warnings <- standard$warnings
    set.seed(20260912L+meta$cell_index)
    standard <- capture_fit(function() suppressMessages(susieR::susie(X,chunk$Y_raw[,j],L=20,max_iter=1000)))
    standard$warnings <- unique(c(first_warnings,standard$warnings)); standard_retry <- TRUE
  }
  set.seed(20260912L+meta$rotation*100000L+meta$cell_index)
  lmm <- capture_fit(function() fit_rotated(asset$X_tilde,X_sq,asset$lambda,chunk$Y_tilde[,j],chunk$y_variance[j]))
  lmm_retry <- FALSE
  if(!isTRUE(lmm$value$outer_converged) || !isTRUE(lmm$value$model$converged)) {
    first_warnings <- lmm$warnings
    set.seed(20260912L+meta$rotation*100000L+meta$cell_index)
    lmm <- capture_fit(function() fit_rotated(asset$X_tilde,X_sq,asset$lambda,chunk$Y_tilde[,j],chunk$y_variance[j],500L,1000L))
    lmm$warnings <- unique(c(first_warnings,lmm$warnings)); lmm_retry <- TRUE
  }
  s <- sets_from_susie(standard$value,colnames(X))
  l <- sets_from_susie(lmm$value$model,colnames(X))
  results <- list(
    record_summary(meta,"SuSiE",s$sets,s$lbf,list(converged=isTRUE(standard$value$converged),
      warnings=standard$warnings,seconds=standard$seconds,retried=standard_retry,max_pip=max(standard$value$pip))),
    record_summary(meta,"susieLMM",l$sets,l$lbf,list(converged=isTRUE(lmm$value$model$converged)&&isTRUE(lmm$value$outer_converged),
      warnings=lmm$warnings,seconds=lmm$seconds,retried=lmm_retry,max_pip=max(lmm$value$model$pip),
      sigma2=lmm$value$sigma2,sigma_g2=lmm$value$sigma_g2,outer_iterations=lmm$value$outer_iterations)))
  atomic_save(list(cell_name=meta$cell_name,results=results,susieR_version=as.character(packageVersion("susieR")),
                  susieLMM_version=as.character(packageVersion("susieLMM"))),path)
  rm(standard,lmm,s,l,results); gc()
}
message("Finished task ",task)
