source(file.path(Sys.getenv("JOST_PC_ROOT"),"code/common.R"))
model <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"));stopifnot(model %in% 1:6)
dat <- readRDS(file.path(base,"data/jost_data.rds"))
meta <- readRDS(file.path(assets,"cell_manifest.rds"))
folds <- readRDS(file.path(assets,"ntc_fold_manifest.rds"))
stopifnot(identical(dim(dat$X),c(7559L,4098L)),nrow(folds)==2110L,
  identical(colnames(dat$Y_all),dat$cell_meta$cell_name),
  identical(rownames(dat$X),rownames(dat$Y_all)),
  identical(dat$cell_meta$cell_name[meta$cell_index],meta$cell_name),
  identical(dat$cell_meta$cell_name[folds$cell_index],folds$cell_name),
  all(dat$cell_meta$is_ntc[folds$cell_index]))
X <- readRDS(file.path(base,"assets/selected_X.rds"))
stopifnot(identical(X,dat$X))
train <- folds$cell_index[if(model<=5) folds$fold!=model else rep(TRUE,nrow(folds))]
query <- meta[meta$model_id==model,]
stopifnot(!length(intersect(train,query$cell_index)),
          length(train)==if(model<=5) 1688L else 2110L)
if(model==1L) {
  baseline <- read.csv(file.path(root,"baseline/paired_ntc_summary.csv"))
  cell <- query[1,]
  check <- capture_fit(X,dat$Y_all[,cell$cell_index],100L)
  error <- abs(max(check$fit$pip)-baseline$max_pip_susie[match(cell$cell_name,baseline$cell_name)])
  stopifnot(isTRUE(check$fit$converged),error<1e-8)
  save_new(list(baseline_max_pip_error=error,cell_index=cell$cell_index,
    warnings=check$warnings),file.path(assets,"baseline_validation.rds"))
  message("Unmodified SuSiE baseline max-PIP error: ",error)
  rm(check)
}
rm(X)
set.seed(1448145L+model)
message("Learning 30 PCs for model ",model," from ",length(train)," training NTCs")
pca <- irlba::prcomp_irlba(t(dat$Y_all[,train,drop=FALSE]),n=30L,center=TRUE,scale.=FALSE)
U <- pca$rotation
stopifnot(identical(dim(U),c(7559L,30L)),max(abs(crossprod(U)-diag(30)))<1e-8)
# The existing Figure 5 responses have no gene-wise control-mean subtraction.
# Keep those responses and the dictionary fixed; change only PC projection.
Y <- dat$Y_all[,query$cell_index,drop=FALSE]
Ypc <- Y-U%*%crossprod(U,Y)
projection_error <- max(abs(crossprod(U,Ypc)))
stopifnot(projection_error<1e-7*max(1,max(abs(Y))))
projection_fraction <- colSums((Y-Ypc)^2)/colSums(Y^2)
stopifnot(all(is.finite(projection_fraction)),all(projection_fraction>=0),
          all(projection_fraction<=1+1e-8))
save_new(list(model_id=model,rotation=U,center=pca$center,sdev=pca$sdev,
  training_cells=dat$cell_meta$cell_name[train],seed=1448145L+model,
  n_pcs=30L,response_control_mean_subtracted=FALSE,
  dictionary_pc_projected=FALSE,orthogonality_error=projection_error,
  session=sessionInfo()),file.path(assets,sprintf("model_%02d.rds",model)))
for(task in unique(query$task)) {
  ids <- which(query$task==task)
  save_new(list(task=task,model_id=model,meta=query[ids,],
    Y_pc=Ypc[,ids,drop=FALSE],projection_fraction=projection_fraction[ids]),
    file.path(assets,sprintf("chunk_%04d.rds",task)))
}
save_new(list(model_id=model,n_training=length(train),n_queries=nrow(query),
  n_chunks=length(unique(query$task)),projection_error=projection_error,
  session=sessionInfo()),file.path(assets,sprintf("prepared_%02d.rds",model)))
message("Prepared model ",model)
