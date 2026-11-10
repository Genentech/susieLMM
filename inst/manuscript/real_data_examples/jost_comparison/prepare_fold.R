#!/usr/bin/env Rscript
# Reuse the exact preparation loop for a single independently scheduled fold.
# The shared dictionary and cell manifest must already have been prepared.
root <- Sys.getenv("JOST_COMPARISON_ROOT")
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")),nzchar(root))
args <- commandArgs(TRUE)
rotation <- if(length(args)) as.integer(args[1]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
stopifnot(rotation %in% 1:5)
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
suppressPackageStartupMessages(library(corpcor))
dat <- readRDS("/cv/scratch/u/chub9/susielmm/jost_crossfit/data/jost_data.rds")
meta <- readRDS(file.path(root,"assets","cell_manifest.rds"))
X_centered <- scale(dat$X,center=TRUE,scale=FALSE)
fold_sizes <- vapply(1:5,function(r) 844L+sum(meta$role=="positive" & meta$fold==r,na.rm=TRUE),integer(1))
offset <- if(rotation==1L) 0L else sum(ceiling(fold_sizes[seq_len(rotation-1L)]/10))
chunks <- vector("list",offset)
expressions <- parse(file.path(script_dir,"prepare.R"))
is_loop <- vapply(expressions,function(x) is.call(x) && identical(x[[1]],as.name("for")) && identical(x[[2]],as.name("r")),logical(1))
stopifnot(sum(is_loop)==1L)
loop <- expressions[[which(is_loop)]]
loop[[3]] <- rotation
eval(loop)
write.csv(do.call(rbind,chunks),file.path(root,"assets",sprintf("chunks_rotation_%d.csv",rotation)),row.names=FALSE)
writeLines("complete",file.path(root,"assets",sprintf("prepared_rotation_%d.txt",rotation)))
