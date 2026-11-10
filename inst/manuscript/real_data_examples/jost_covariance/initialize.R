source(file.path(Sys.getenv("JOST_COVARIANCE_ROOT"), "code/common.R"))
for (folder in c("assets", "results", "summary", "figures"))
  dir.create(file.path(root, folder), showWarnings=FALSE)
if (file.exists(file.path(assets, "initialized.rds"))) stop("Run already initialized.")
dat <- readRDS(file.path(base, "data/jost_data.rds"))
folds <- readRDS(file.path(base, "assets/ntc_fold_manifest.rds"))
stopifnot(identical(dim(dat$X), c(7559L, 4098L)), nrow(folds)==2110L,
          identical(colnames(dat$Y_all), dat$cell_meta$cell_name),
          identical(rownames(dat$X), rownames(dat$Y_all)))
old_X <- readRDS(file.path(base, "assets/selected_X.rds"))
stopifnot(identical(dat$X, old_X)); rm(old_X)
stopifnot(identical(dat$cell_meta$cell_name[folds$cell_index], folds$cell_name),
          all(dat$cell_meta$is_ntc[folds$cell_index]), all(table(folds$fold)==422L))
meta <- dat$cell_meta
meta$cell_index <- seq_len(nrow(meta))
meta$role <- ifelse(meta$is_ntc, "NTC", ifelse(meta$true_gene %in% colnames(dat$X), "positive", "excluded"))
meta$model_id <- 6L
meta$model_id[folds$cell_index] <- folds$fold
meta <- meta[meta$role!="excluded", ]
stopifnot(sum(meta$role=="NTC")==2110L, sum(meta$role=="positive")==14025L)
meta$task <- NA_integer_
task <- 0L
for (model in 1:6) {
  ids <- which(meta$model_id==model)
  for (start in seq.int(1L, length(ids), by=10L)) {
    task <- task+1L
    at <- ids[seq.int(start, min(start+9L,length(ids)))]
    meta$task[at] <- task
  }
}
stopifnot(task==1618L, !anyNA(meta$task))
chunks <- do.call(rbind,lapply(split(meta,meta$task), function(x)
  data.frame(task=x$task[1], model_id=x$model_id[1], role=x$role[1], n_cells=nrow(x))))
chunks <- chunks[order(chunks$task), ]
save_new(meta, file.path(assets,"cell_manifest.rds"))
save_new(folds, file.path(assets,"ntc_fold_manifest.rds"))
save_new(chunks,file.path(assets,"chunks.rds"))
write.csv(chunks,file.path(assets,"chunks.csv"),row.names=FALSE)

# Preserve the accepted paired NTC refits, not the older PDF-extracted maxima.
paired_fits <- readRDS(file.path(base,"exploration_output/exploration_combined.rds"))$metrics
baseline_ntc <- paired_fits[paired_fits$method=="SuSiE",]
baseline_ntc <- baseline_ntc[order(baseline_ntc$cell_index),]
baseline_topk <- read.csv(file.path(base,"baseline/top_k_accuracy.csv"))
stopifnot(nrow(baseline_ntc)==2110L, all(is.finite(baseline_ntc$max_pip)),
          abs(mean(baseline_ntc$max_pip)-0.312030)<1e-6,
          all(baseline_topk$n==14025), all(table(baseline_topk$Method)==200))
old_chunks <- readRDS(file.path(base,"assets/chunk_manifest.rds"))
old <- lapply(old_chunks$chunk_task,function(i) {
  record <- readRDS(file.path(base,"output",sprintf("result_chunk_%04d.rds",i)))
  stopifnot(record$susieR_version=="0.16.6", record$susieLMM_version=="0.0.18")
  record$results
})
old <- do.call(rbind,old); old <- old[order(old$cell_index),]
ordered_folds <- folds[order(folds$cell_index),]
stopifnot(identical(old$cell_name,ordered_folds$cell_name),
          identical(old$cell_index,ordered_folds$cell_index),
          identical(old$cell_name,baseline_ntc$cell_name),
          abs(mean(old$max_pip_susieLMM)-0.262365)<1e-6)
paired_lmm <- paired_fits[paired_fits$method=="susieLMM",]
paired_lmm <- paired_lmm[order(paired_lmm$cell_index),]
stopifnot(identical(paired_lmm$cell_name,old$cell_name),
          max(abs(paired_lmm$max_pip-old$max_pip_susieLMM))<1e-8)
old$max_pip_susie <- baseline_ntc$max_pip
old$n_cs_susie <- baseline_ntc$n_cs
old$n_cs_correlation <- paired_lmm$n_cs
save_new(list(ntc=old, topk=baseline_topk),file.path(assets,"baselines.rds"))

# Verify unchanged column-centering conventions against the existing rotation.
old_asset <- readRDS(file.path(base,"assets/rotated_fold_01.rds"))
Xc <- scale(dat$X,center=TRUE,scale=FALSE)
stopifnot(max(abs(colSums(Xc^2)-colSums(old_asset$X_tilde^2)))<1e-8)
rm(old_asset,dat,Xc); gc()

# Small numerical check of the cached fitter against the installed package.
set.seed(928)
X <- matrix(rnorm(80*35),80,35)
C <- 0.6^abs(outer(1:80,1:80,"-")) * outer(seq(.4,1.8,length.out=80),seq(.4,1.8,length.out=80))
C <- C/mean(diag(C))
y <- 2*X[,1]+drop(t(chol(C)) %*% rnorm(80))+rnorm(80)
e <- eigen(C,symmetric=TRUE); Xt <- crossprod(e$vectors,scale(X,TRUE,FALSE))
cached <- fit_rotated(Xt,Xt^2,e$values,drop(crossprod(e$vectors,y-mean(y))),var(y))
direct <- suppressWarnings(susieLMM::susieLMM(X,y,C,L=20,standardize=FALSE,diagnostics=FALSE,verbose=FALSE))
delta <- max(abs(cached$model$pip-direct$model$pip))
stopifnot(delta<1e-6)
save_new(list(initialized=Sys.time(), cached_fit_max_pip_error=delta,
              source_data=file.path(base,"data/jost_data.rds"),
              source_md5=tools::md5sum(file.path(base,"data/jost_data.rds")),
              n_ntc=2110L,n_positive=14025L,n_chunks=1618L,
              normalization="Existing SCTransform profiles held fixed",
              settings=list(L=20,standardize=FALSE,max_outer_iter=100,final_max_iter=100,tol=1e-4),
              baseline_note="Current paired SuSiE NTC refits and existing Top-K curves retained; all NTC fits matched by cell identity.",
              session=sessionInfo()),file.path(assets,"initialized.rds"))
message("Initialized separate covariance run; cached-fitter max PIP error: ",delta)
