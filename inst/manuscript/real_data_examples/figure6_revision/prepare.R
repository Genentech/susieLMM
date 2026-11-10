#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
suppressPackageStartupMessages({
  library(Seurat); library(SingleCellExperiment); library(Matrix)
  library(corpcor); library(irlba)
})
accepted <- readRDS(args[1])
public <- readRDS(args[2])
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
counts <- SummarizedExperiment::assay(public, "counts")
symbols <- as.character(SummarizedExperiment::rowData(public)$gene_short_name)
keep <- !is.na(symbols) & nzchar(symbols) & !duplicated(symbols)
counts <- counts[keep,,drop=FALSE]
rownames(counts) <- symbols[keep]
meta <- as.data.frame(SummarizedExperiment::colData(public))
meta$response <- ifelse(meta$product_name == "Vehicle", "Vehicle",
                        paste(meta$product_name,meta$dose,sep="_"))
rm(public, symbols, keep); gc()
future::plan("sequential")
options(future.globals.maxSize=100*1024^3)
set.seed(1448145)
obj <- CreateSeuratObject(counts=counts, meta.data=meta)
rm(counts); gc()
obj <- SCTransform(obj, return.only.var.genes=FALSE, seed.use=1448145, verbose=TRUE)
cells <- as.matrix(GetAssayData(obj, assay="SCT", layer="scale.data")[rownames(accepted$X),])
meta <- obj@meta.data
rm(obj); gc()
vehicle <- which(meta$product_name == "Vehicle")
treated <- which(meta$product_name != "Vehicle")
responses <- colnames(accepted$Y)
idx <- match(meta$response[treated], responses)
stopifnot(!anyNA(idx))
G <- sparseMatrix(i=treated,j=idx,x=1,dims=c(ncol(cells),length(responses)))
reconstructed <- as.matrix(cells %*% G)
relative_rms <- sqrt(sum((reconstructed-accepted$Y)^2)/sum(accepted$Y^2))
stopifnot(relative_rms < 1e-7)
control <- cells[,vehicle,drop=FALSE]
saveRDS(list(cells=control,meta=meta[vehicle,,drop=FALSE]),
        file.path(out,"controls.rds"),compress=FALSE)
means <- rowMeans(control)
set.seed(1448145)
pcs <- prcomp_irlba(t(control),n=30L)
sizes <- tabulate(idx, length(responses))
centered <- accepted$Y - tcrossprod(means,sizes)
pc_y <- centered-pcs$rotation%*%crossprod(pcs$rotation,centered)
# Cache independent biological-replicate pseudobulks for later validation.
rep_labels <- sort(unique(as.character(meta$replicate[treated])))
rep_sums <- lapply(rep_labels,function(label) {
  k <- treated[as.character(meta$replicate[treated]) == label]
  ri <- match(meta$response[k],responses)
  g <- sparseMatrix(i=k,j=ri,x=1,dims=c(ncol(cells),length(responses)))
  list(Y=as.matrix(cells%*%g),n=tabulate(ri,length(responses)))
})
names(rep_sums) <- rep_labels
saveRDS(list(replicates=rep_sums,responses=responses),
        file.path(out,"replicate_responses.rds"),compress=FALSE)
rm(cells, reconstructed, G, rep_sums); gc()
message("Precomputing covariance eigendecomposition and rotated dictionary")
eig <- eigen(accepted$Sigma,symmetric=TRUE)
Xc <- scale(accepted$X,center=TRUE,scale=FALSE)
Xt <- crossprod(eig$vectors,Xc)
saveRDS(list(X=accepted$X,Y_raw=accepted$Y,Y_centered=centered,Y_pc=pc_y,
             Sigma=accepted$Sigma,eig=eig,X_tilde=Xt,X_sd=apply(Xc,2,sd),
             control_mean=means,control_rotation=pcs$rotation,group_sizes=sizes,
             meta=accepted$Y_meta,responses=responses,
             provenance=list(relative_rms=relative_rms,n_vehicle=length(vehicle),
               replicates=rep_labels,seed=1448145,
               versions=sapply(c("Seurat","sctransform"),
                               function(p)as.character(packageVersion(p))))),
        file.path(out,"prepared.rds"),compress=FALSE)
writeLines(c(paste("Response reconstruction relative RMS:",relative_rms),
             paste("Control cells:",length(vehicle)),
             paste("Biological replicate labels:",paste(rep_labels,collapse=", "))),
           file.path(out,"preparation.txt"))
message("Preparation complete")
