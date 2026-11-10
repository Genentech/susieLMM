stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);root<-args[1];mode<-args[2]
suppressPackageStartupMessages(library(corpcor))
path<-if(mode=="real")"prepared.rds" else "validation_prepared.rds"
dat<-readRDS(file.path(root,path))
controls<-readRDS(file.path(root,"controls.rds"))$cells
if(mode=="validation") controls<-controls[,dat$provenance$training_indices,drop=FALSE]
if(mode=="real") saveRDS(apply(controls,1,var),file.path(root,"control_gene_variance.rds"))
message("Estimating full covariance for ",mode)
Sigma<-corpcor::cov.shrink(t(controls),verbose=FALSE)
provenance<-list(correlation_shrinkage=attr(Sigma,"lambda"),
                variance_shrinkage=attr(Sigma,"lambda.var"),
                diagonal_quantiles=quantile(diag(Sigma)),mean_variance=mean(diag(Sigma)))
# Scalar normalization changes variance-component units, not the covariance family.
Sigma<-Sigma/mean(diag(Sigma))
rm(controls);gc()
message("Computing covariance eigendecomposition")
eig<-eigen(Sigma,symmetric=TRUE)
result<-list(X=dat$X,Y_centered=dat$Y_centered,Sigma=Sigma,eig=eig,
             X_tilde=crossprod(eig$vectors,scale(dat$X,TRUE,FALSE)),X_sd=dat$X_sd,
             responses=dat$responses,truth=dat$truth,meta=dat$meta,provenance=provenance)
saveRDS(result,file.path(root,paste0("covariance_",mode,"_prepared.rds")),compress=FALSE)
print(provenance)
message("Covariance preparation complete")
