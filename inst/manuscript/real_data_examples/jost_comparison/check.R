#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
stopifnot(threshold_for(c(-Inf,-Inf,2,2),.25)==2,
          threshold_for(c(-Inf,-Inf,2,2),.5)==-Inf,
          threshold_for(c(-Inf,-Inf),0)==-Inf,
          threshold_for(c(1,2,3,4),.25)==3)
parsed <- sets_from_rnaf(list("A,B;C",c(2,3)))
stopifnot(identical(parsed$sets,list(c("A","B"),"C")),identical(parsed$lbf,c(2,3)),
          !length(sets_from_rnaf(list("unassigned"))$sets))
for(f in list.files(script_dir,pattern="[.]R$",full.names=TRUE)) {
  parse(f)
  message("Parsed ",basename(f))
}
for(p in c("susieR","susieLMM","RNAFingerprinting","ggplot2","patchwork","corpcor")) {
  message(p,": ",packageVersion(p))
}
print(Sys.which(c("pdflatex","latexmk","bibtex","pdftoppm","gs")))
