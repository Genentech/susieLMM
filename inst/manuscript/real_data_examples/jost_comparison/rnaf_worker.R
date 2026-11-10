#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
r <- if(length(args)) as.integer(args[1]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
suppressPackageStartupMessages(library(RNAFingerprinting))
source_dir <- "/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/rna-fingerprinting"
commit <- system2("git",c("-C",source_dir,"rev-parse","HEAD"),stdout=TRUE)
stopifnot(identical(commit,"4004c8d04c41cdccff22b982411121cc574d5ed1"))
asset <- readRDS(file.path(root,"assets",sprintf("rnaf_%d.rds",r)))
fingerprints <- readRDS(file.path(root,"assets","fingerprints.rds"))
meta <- asset$query_meta
stopifnot(!length(intersect(meta$cell_name,asset$train_cells)),
          identical(colnames(asset$data)[asset$condition_meta!="control"],meta$cell_name))
ns <- asNamespace("RNAFingerprinting")
e <- new.env(parent=ns)
classifier <- get("classify",ns)
environment(classifier) <- e
e$susie_plus <- function(...) {
  fit <- get("susie_plus",ns)(...)
  e$fit_diagnostics <- c(e$fit_diagnostics,list(list(converged=isTRUE(fit$converged),niter=fit$niter)))
  fit
}
# All released cell-level computations remain in classify(). This map adds
# durable checkpoints and independent per-cell RNG streams for resumability.
e$pbmclapply <- function(X,FUN,mc.cores=1,...) {
  parallel::mclapply(X,function(j) {
    path <- file.path(root,"rnaf",sprintf("rotation_%d_cell_%05d.rds",r,meta$cell_index[j]))
    if(file.exists(path)) {
      old <- readRDS(path)
      stopifnot(identical(old$summary$cell_name,meta$cell_name[j]))
      return(old$answer)
    }
    set.seed(20260912L+r*100000L+meta$cell_index[j])
    e$fit_diagnostics <- list()
    result <- tryCatch(capture_fit(function() FUN(j)),error=function(err) list(error=conditionMessage(err)))
    if(!is.null(result$error)) {
      atomic_save(list(meta=meta[j,],error=result$error),paste0(path,".error"))
      stop(result$error)
    }
    sets <- sets_from_rnaf(result$value)
    stopifnot(length(e$fit_diagnostics)>0L)
    record <- record_summary(meta[j,],"RNA Fingerprinting",sets$sets,sets$lbf,
      list(converged=all(vapply(e$fit_diagnostics,function(x) x$converged,logical(1))),
           fits=e$fit_diagnostics,warnings=result$warnings,seconds=result$seconds))
    atomic_save(list(answer=result$value,summary=record,source_commit=commit),path)
    result$value
  },mc.cores=mc.cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
}
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","1"))
set.seed(1448145)
result <- classifier(data=asset$data,condition_meta=asset$condition_meta,
                     fingerprints=fingerprints,group_level=FALSE,top=100,mc.cores=cores)
stopifnot(identical(names(result$full_assignment),meta$cell_name))
paths <- file.path(root,"rnaf",sprintf("rotation_%d_cell_%05d.rds",r,meta$cell_index))
stopifnot(all(file.exists(paths)))
atomic_save(list(result=result,session=sessionInfo(),source_commit=commit),file.path(root,sprintf("rnaf_rotation_%d.rds",r)))
message("Completed RNA Fingerprinting rotation ",r)
