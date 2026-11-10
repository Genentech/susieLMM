#!/usr/bin/env Rscript
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
for(path in list.files(script_dir,pattern="\\.R$",full.names=TRUE)) parse(path)
records <- list()
sample_limit <- as.integer(Sys.getenv("JOST_PROGRESS_SAMPLE","500"))
set.seed(20260912)
for(kind in c("raw","rnaf")) {
  paths <- list.files(file.path(root,kind),pattern="^rotation_[1-5]_cell_[0-9]+\\.rds$",full.names=TRUE)
  message(kind,": ",length(paths)," / 18245 checkpoints; ",
          length(list.files(file.path(root,kind),pattern="\\.error$"))," error records")
  if(length(paths)>sample_limit) paths <- sample(paths,sample_limit)
  message("Auditing ",length(paths)," sampled ",kind," checkpoints")
  for(path in paths) {
    z <- readRDS(path)
    batch <- if(kind=="raw") z$results else list(z$summary)
    for(x in batch) records[[length(records)+1L]] <- data.frame(
      method=x$method,role=x$evaluation_role,converged=isTRUE(x$converged),
      warned=length(x$warnings)>0L,retried=isTRUE(x$retried),seconds=x$seconds)
  }
}
if(length(records)) {
  d <- do.call(rbind,records)
  print(do.call(rbind,lapply(split(d,d$method),function(x) data.frame(
    method=x$method[1],n=nrow(x),nonconverged=sum(!x$converged),
    warned=sum(x$warned),retried=sum(x$retried),
    median_seconds=median(x$seconds),max_seconds=max(x$seconds)))),row.names=FALSE)
}
