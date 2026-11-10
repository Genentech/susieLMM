source(file.path(Sys.getenv("JOST_COVARIANCE_ROOT"), "code/common.R"))
stopifnot(file.exists(file.path(assets,"initialized.rds")))
model <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID")); stopifnot(model %in% 1:6)
dat <- readRDS(file.path(base,"data/jost_data.rds"))
meta <- readRDS(file.path(assets,"cell_manifest.rds"))
folds <- readRDS(file.path(assets,"ntc_fold_manifest.rds"))
train <- folds$cell_index[if(model<=5) folds$fold!=model else rep(TRUE,nrow(folds))]
query <- meta[meta$model_id==model,]
stopifnot(!length(intersect(train,query$cell_index)),
          length(train)==if(model<=5) 1688L else 2110L)
if(model<=5) {
  old <- readRDS(file.path(base,"assets",sprintf("raw_Y_fold_%02d.rds",model)))
  stopifnot(identical(old$cell_index, query$cell_index),
            identical(unname(old$Y_raw),unname(dat$Y_all[,query$cell_index,drop=FALSE])))
  rm(old)
}
message("Model ",model,": estimating covariance on ",length(train)," training NTCs")
C <- corpcor::cov.shrink(t(dat$Y_all[,train,drop=FALSE]),verbose=FALSE)
variance_diag <- diag(C)
if(model<=5) {
  old_sigma <- readRDS(file.path(base,"assets",sprintf("Sigma_fold_%02d.rds",model)))
  correlation_error <- max(abs(cov2cor(C)-old_sigma))
  stopifnot(correlation_error<1e-8)
  rm(old_sigma)
} else correlation_error <- NA_real_
normalizer <- mean(variance_diag)
stopifnot(is.finite(normalizer),normalizer>0)
Sigma <- C/normalizer
save_new(Sigma,file.path(assets,sprintf("Sigma_%02d.rds",model)))
diagnostic <- data.frame(model_id=model,n_training=length(train),n_queries=nrow(query),
  mean_diagonal_before=normalizer,mean_diagonal_after=mean(diag(Sigma)),
  variance_p10=unname(quantile(variance_diag,.1)),variance_p50=median(variance_diag),
  variance_p90=unname(quantile(variance_diag,.9)),variance_cv=sd(variance_diag)/normalizer,
  lambda_correlation=attr(C,"lambda"),lambda_variance=attr(C,"lambda.var"),
  old_correlation_max_error=correlation_error)
rm(C); gc()
message("Eigendecomposing covariance for model ",model)
e <- eigen(Sigma,symmetric=TRUE); stopifnot(min(e$values)>-1e-5)
Xc <- scale(dat$X,TRUE,FALSE)
X_tilde <- crossprod(e$vectors,Xc)
save_new(list(model_id=model,X_tilde=X_tilde,lambda=pmax(e$values,0),
              perturbation_names=colnames(dat$X),training_cells=dat$cell_meta$cell_name[train]),
         file.path(assets,sprintf("model_%02d.rds",model)))
Yc <- dat$Y_all[,query$cell_index,drop=FALSE]
Yc <- sweep(Yc,2,colMeans(Yc),"-")
Yt <- crossprod(e$vectors,Yc)
for(task in unique(query$task)) {
  ids <- which(query$task==task)
  save_new(list(task=task,model_id=model,meta=query[ids,],Y_tilde=Yt[,ids,drop=FALSE],
                y_variance=colSums(Yc[,ids,drop=FALSE]^2)/(nrow(Yc)-1)),
           file.path(assets,sprintf("chunk_%04d.rds",task)))
}
write.csv(diagnostic,file.path(assets,sprintf("covariance_diagnostics_%02d.csv",model)),row.names=FALSE)
save_new(list(model_id=model,n_chunks=length(unique(query$task)),session=sessionInfo()),
         file.path(assets,sprintf("prepared_%02d.rds",model)))
print(diagnostic)
