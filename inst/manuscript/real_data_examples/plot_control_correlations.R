#!/usr/bin/env Rscript
# Supplementary gene-correlation heatmaps, using the original saved Sigma.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==3L,args[2] %in% c("jost","chemical"))
suppressPackageStartupMessages(library(pheatmap))
dat <- readRDS(args[1]); Sigma <- dat$Sigma
stopifnot(is.matrix(Sigma),nrow(Sigma)>=1500L,!is.null(rownames(Sigma)))
set.seed(42)
subset_idx <- sample(rownames(Sigma),1500)
Sigma_sub <- Sigma[subset_idx,subset_idx]
limit <- if(args[2]=="jost") 0.1 else 0.02
my_breaks <- seq(-limit,limit,length.out=100)
my_colors <- colorRampPalette(c("navy","white","firebrick3"))(100)
plt_cor <- pheatmap(Sigma_sub,show_rownames=FALSE,show_colnames=FALSE,
  treeheight_row=15,treeheight_col=15,color=my_colors,breaks=my_breaks,
  main="Gene-Gene Correlation (Subset of 1,500 Genes)",silent=TRUE)
pdf(args[3],width=8,height=8)
print(plt_cor)
dev.off()
