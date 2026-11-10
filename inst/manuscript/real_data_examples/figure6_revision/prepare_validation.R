#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==1L)
root <- args[1]
suppressPackageStartupMessages({
  library(RNAFingerprinting);library(RNAFingerprintingData);library(corpcor);library(irlba)
})
dat <- readRDS("/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/full_sct_raw/processed_data.rds")
ctrl <- readRDS(file.path(root,"controls.rds"))
X <- dat$X
rm(dat);gc()
set.seed(20260912)
# Stratify the downstream train/held-out split by biological replicate.
strata <- split(seq_len(ncol(ctrl$cells)),as.character(ctrl$meta$replicate))
training <- sort(unlist(lapply(strata,function(i)sample(i,floor(2*length(i)/3)))))
heldout <- setdiff(seq_len(ncol(ctrl$cells)),training)
train <- ctrl$cells[,training,drop=FALSE]
hold <- ctrl$cells[,heldout,drop=FALSE]
train_mean <- rowMeans(train)
Sigma <- corpcor::cor.shrink(t(train),verbose=FALSE)
set.seed(1448145)
pcs <- irlba::prcomp_irlba(t(train),n=30L)
dictionary <- RNAFingerprintingData::LoadPrecomputedDictionary(name="gwps",gene_key="SYMBOL")
fp <- dictionary$fingerprints
fp$Lambdas <- fp$Lambdas[rownames(X),colnames(X),drop=FALSE]
fp$dists <- lapply(fp$dists[colnames(X)],function(z)z[rownames(X),,drop=FALSE])
stopifnot(max(abs(fp$Lambdas-X))<1e-10)
nrep <- 50L; snrs <- c(0,.01,.05,.25,1,4); ncell <- 200L
noise_variance <- mean(apply(hold,1,var))/ncell
Y <- matrix(0,nrow(X),nrep*length(snrs),dimnames=list(rownames(X),NULL))
truth <- vector("list",ncol(Y)); meta <- vector("list",ncol(Y))
set.seed(20260913)
for(rep in seq_len(nrep)) {
  causal <- sample(colnames(X),3)
  signs <- sample(c(-1,1),3,replace=TRUE)
  draws <- sapply(causal,function(name)rnorm(nrow(X),fp$dists[[name]][,1],fp$dists[[name]][,2]))
  direction <- as.vector(draws%*%signs)
  direction <- direction/sqrt(mean((direction-mean(direction))^2))
  background <- rowMeans(hold[,sample(ncol(hold),ncell,replace=TRUE),drop=FALSE])
  for(k in seq_along(snrs)) {
    i <- (rep-1)*length(snrs)+k
    Y[,i] <- background+sqrt(snrs[k]*noise_variance)*direction
    truth[[i]] <- if(snrs[k]>0)causal else character()
    meta[[i]] <- data.frame(task=i,replicate=rep,snr=snrs[k],n_cells=ncell)
  }
}
colnames(Y) <- sprintf("empirical_%03d",seq_len(ncol(Y)))
centered <- Y-train_mean
pc_y <- centered-pcs$rotation%*%crossprod(pcs$rotation,centered)
eig <- eigen(Sigma,symmetric=TRUE)
saveRDS(list(X=X,Y_raw=Y,Y_centered=centered,Y_pc=pc_y,Sigma=Sigma,
    eig=eig,X_tilde=crossprod(eig$vectors,scale(X,TRUE,FALSE)),X_sd=apply(X,2,sd),
    truth=truth,meta=do.call(rbind,meta),responses=colnames(Y),
    provenance=list(train_cells=length(training),heldout_cells=length(heldout),
      training_indices=training,heldout_indices=heldout,noise_variance=noise_variance,
      shared_SCT_normalization=TRUE,split_seed=20260912,simulation_seed=20260913)),
  file.path(root,"validation_prepared.rds"),compress=FALSE)
message("Saved validation input; running released downstream classifier")
# Each column is a preaggregated mean response. group_level=TRUE preserves the
# group-level classifier (no single-cell outlier dummies). One column per group
# makes control-mean/PC subtraction algebraically exact on that mean response.
combined <- cbind(train,Y)
labels <- c(rep("control",ncol(train)),colnames(Y))
names(labels) <- colnames(combined)
set.seed(1448145)
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/seeded_classifier.R")
result <- seeded_classifier()(combined,labels,fp,group_level=TRUE,
                                     top=100,mc.cores=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","8")))
saveRDS(list(result=result,responses=colnames(Y),truth=truth,meta=do.call(rbind,meta),
             monte_carlo_seed_rule="1448145 + query index"),
        file.path(root,"validation_rnaf.rds"))
message("Validation RNA Fingerprinting complete")
