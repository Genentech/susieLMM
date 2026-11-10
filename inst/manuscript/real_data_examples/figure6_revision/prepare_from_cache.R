#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);root<-args[1]
suppressPackageStartupMessages(library(irlba))
accepted<-readRDS("/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/full_sct_raw/processed_data.rds")
ctrl<-readRDS(file.path(root,"controls.rds"))
replicates<-readRDS(file.path(root,"replicate_responses.rds"))
reconstructed<-Reduce("+",lapply(replicates$replicates,`[[`,"Y"))
relative_rms<-sqrt(sum((reconstructed-accepted$Y)^2)/sum(accepted$Y^2))
stopifnot(relative_rms<1e-7)
means<-rowMeans(ctrl$cells)
set.seed(1448145)
pcs<-prcomp_irlba(t(ctrl$cells),n=30L)
sizes<-Reduce("+",lapply(replicates$replicates,`[[`,"n"))
stopifnot(identical(as.integer(sizes),as.integer(accepted$validation$group_sizes)))
centered<-accepted$Y-tcrossprod(means,sizes)
pc_y<-centered-pcs$rotation%*%crossprod(pcs$rotation,centered)
message("Computing shared eigendecomposition")
eig<-eigen(accepted$Sigma,symmetric=TRUE)
Xc<-scale(accepted$X,TRUE,FALSE)
Xt<-crossprod(eig$vectors,Xc)
saveRDS(list(X=accepted$X,Y_raw=accepted$Y,Y_centered=centered,Y_pc=pc_y,
    Sigma=accepted$Sigma,eig=eig,X_tilde=Xt,X_sd=apply(Xc,2,sd),
    control_mean=means,control_rotation=pcs$rotation,group_sizes=sizes,
    meta=accepted$Y_meta,responses=colnames(accepted$Y),
    provenance=list(relative_rms=relative_rms,n_vehicle=ncol(ctrl$cells),
      replicates=names(replicates$replicates),seed=1448145,
      reconstruction="sum of cached biological-replicate responses",
      versions=sapply(c("irlba","susieR","susieLMM"),function(p)as.character(packageVersion(p))))),
  file.path(root,"prepared.rds"),compress=FALSE)
writeLines(c(paste("Response reconstruction relative RMS:",relative_rms),
             paste("Control cells:",ncol(ctrl$cells)),
             paste("Biological replicate labels:",paste(names(replicates$replicates),collapse=", "))),
           file.path(root,"preparation.txt"))
message("Preparation complete")
