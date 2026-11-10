#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages({library(susieLMM);library(susieR)})
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/helpers.R")
set.seed(20260911)
n <- 120L; p <- 80L
X <- matrix(rnorm(n*p),n,p)
X <- sweep(X,2,seq(.02,2,length.out=p),"*")
Sigma <- .5^abs(outer(seq_len(n),seq_len(n),"-"))
y <- X[,1]*3+X[,p]*2+as.vector(t(chol(Sigma))%*%rnorm(n))
eig <- eigen(Sigma,symmetric=TRUE)
dat <- list(eig=eig,X_tilde=crossprod(eig$vectors,scale(X,TRUE,FALSE)),X_sd=apply(X,2,sd))
cached <- cached_lmm(dat)
for(s in c(FALSE,TRUE)) {
  direct <- susieLMM(X,y,Sigma,L=5,standardize=s,diagnostics=FALSE,verbose=FALSE)
  fast <- cached(X,y,Sigma,L=5,standardize=s,diagnostics=FALSE,verbose=FALSE)
  stopifnot(isTRUE(all.equal(direct$model$pip,fast$model$pip,tolerance=1e-8)),
            isTRUE(all.equal(direct$beta,fast$beta,tolerance=1e-8)),
            isTRUE(all.equal(direct$sigma_g2,fast$sigma_g2,tolerance=1e-8)))
  cat("Cache equivalence passed; outer standardize=",s,"\n")
}
Sigma_hat<-.8*diag(n)+.2*Sigma
attr(Sigma_hat,"lambda")<-.8
eig_hat<-eigen(Sigma_hat,symmetric=TRUE)
hat<-list(Sigma=Sigma_hat,eig=eig_hat,
          X_tilde=crossprod(eig_hat$vectors,scale(X,TRUE,FALSE)),X_sd=apply(X,2,sd))
raw<-unshrunk_cache(hat)
stopifnot(max(abs(raw$Sigma-Sigma))<1e-12)
fast_raw<-cached_lmm(raw)
direct<-susieLMM(X,y,Sigma,L=5,diagnostics=FALSE,verbose=FALSE)
fast<-fast_raw(X,y,raw$Sigma,L=5,diagnostics=FALSE,verbose=FALSE)
stopifnot(isTRUE(all.equal(direct$model$pip,fast$model$pip,tolerance=1e-8)))
cat("Unshrunk eigenvalue-transform equivalence passed\n")
