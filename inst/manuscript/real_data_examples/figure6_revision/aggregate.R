#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==1L)
root <- args[1]
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/helpers.R")
out <- file.path(root,"summary"); dir.create(out,showWarnings=FALSE)
prepared <- readRDS(file.path(root,"prepared.rds"))
meta <- prepared$meta[match(prepared$responses,rownames(prepared$meta)),,drop=FALSE]
base <- data.frame(response_name=prepared$responses, Drug=meta$product_name,
                   `Dose (nM)`=meta$dose, target=meta$target, pathway=meta$pathway,
                   check.names=FALSE, stringsAsFactors=FALSE)
rm(prepared); gc()
official <- readRDS(Sys.getenv("FIG6_OFFICIAL_RESULT",
  "/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/official/official_pipeline.rds"))
stopifnot(nrow(base)==752L, !anyDuplicated(base$response_name),
          setequal(base$response_name,official$response_names),
          identical(official$response_names,rownames(official$group_results)))
assignment <- official$group_results[match(base$response_name,official$response_names),
                                     "all_credible_sets.rna_fingerprinting"]
format_assignment <- function(x) {
  if(is.na(x) || x %in% c("unassigned","")) return("")
  sets <- strsplit(x,";",fixed=TRUE)[[1]]
  paste(vapply(sets,function(s) paste0("(",paste(sort(strsplit(s,",",fixed=TRUE)[[1]]),
                                             collapse=" | "),")"),""),collapse="; ")
}
base[["RNA Fingerprinting (official)"]] <- vapply(assignment,format_assignment,"")
methods <- c("susie_mean","lmm_mean","susie_pc")
diagnostics <- vector("list",752L)
for(i in seq_len(752)) {
  path <- file.path(root,"results",sprintf("fit_%04d.rds",i))
  if(!file.exists(path)) path <- file.path(root,"pilot",sprintf("fit_%04d.rds",i))
  x <- readRDS(path); stopifnot(x$task==i,x$response==base$response_name[i])
  diagnostics[[i]] <- do.call(rbind,lapply(methods,function(m) {
    fit <- x$models[[m]]
    stopifnot(!is.null(fit),isTRUE(fit$converged),
              m!="lmm_mean" || isTRUE(fit$outer_converged))
    base[i,m] <<- format_cs(fit$cs)
    data.frame(method=m,converged=fit$converged,
               outer_converged=if(is.null(fit$outer_converged)) NA else fit$outer_converged)
  }))
}
write.csv(base,file.path(out,"mappings.csv"),row.names=FALSE)
diagnostics <- do.call(rbind,diagnostics)
write.csv(aggregate(converged~method,diagnostics,sum),
          file.path(out,"fit_convergence_counts.csv"),row.names=FALSE)
