#!/usr/bin/env Rscript
root <- Sys.getenv("JOST_COMPARISON_ROOT")
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")), nzchar(root))
dir.create(root, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "assets"), showWarnings = FALSE)
suppressPackageStartupMessages({library(corpcor); library(RNAFingerprintingData)})
dat <- readRDS("/cv/scratch/u/chub9/susielmm/jost_crossfit/data/jost_data.rds")
ntc <- readRDS("/cv/scratch/u/chub9/susielmm/jost_crossfit/assets/ntc_fold_manifest.rds")
stopifnot(identical(dim(dat$X), c(7559L,4098L)), nrow(ntc)==2110L,
          identical(colnames(dat$Y_all), dat$cell_meta$cell_name))
meta <- dat$cell_meta
meta$cell_index <- seq_len(nrow(meta))
guide <- read.csv(gzfile("/cv/scratch/u/chub9/susielmm/jost_crossfit/downloads/GSE132080_cell_identities.csv.gz"))
meta$guide <- guide$guide_identity[match(meta$cell_name, guide$cell_barcode)]
stopifnot(!anyNA(meta$guide))
meta$role <- ifelse(meta$is_ntc, "ntc", ifelse(meta$true_gene %in% colnames(dat$X), "positive", "excluded"))
meta$fold <- NA_integer_
meta$fold[match(ntc$cell_name, meta$cell_name)] <- ntc$fold
set.seed(20260912)
for (idx in split(which(meta$role=="positive"), meta$guide[meta$role=="positive"])) {
  meta$fold[idx] <- sample(rep(sample(1:5), length.out=length(idx)))
}
stopifnot(sum(meta$role=="positive")==14025L, !anyNA(meta$fold[meta$role!="excluded"]))
saveRDS(meta, file.path(root,"assets","cell_manifest.rds"))
saveRDS(dat$X, file.path(root,"assets","X.rds"), compress=FALSE)

message("Load released dictionary and verify exact agreement with shared X")
dictionary <- LoadPrecomputedDictionary("gwps", gene_key="SYMBOL")
dictionary$fingerprints$Lambdas <- dictionary$fingerprints$Lambdas[rownames(dat$X),colnames(dat$X),drop=FALSE]
stopifnot(max(abs(dictionary$fingerprints$Lambdas-dat$X)) < 1e-12)
dictionary$fingerprints$dists <- lapply(dictionary$fingerprints$dists[colnames(dat$X)], function(x) x[rownames(dat$X),,drop=FALSE])
stopifnot(!any(vapply(dictionary$fingerprints$dists, function(x) anyNA(x), logical(1))))
saveRDS(dictionary$fingerprints, file.path(root,"assets","fingerprints.rds"), compress=FALSE)
rm(dictionary); gc()

chunks <- list()
X_centered <- scale(dat$X, center=TRUE, scale=FALSE)
for (r in 1:5) {
  calibration_fold <- r %% 5 + 1L
  train <- which(meta$role=="ntc" & !meta$fold %in% c(r,calibration_fold))
  test <- which(meta$role=="ntc" & meta$fold==r)
  calibration <- which(meta$role=="ntc" & meta$fold==calibration_fold)
  positive <- which(meta$role=="positive" & meta$fold==r)
  query <- c(calibration,test,positive)
  query_role <- c(rep("calibration",length(calibration)),rep("test_ntc",length(test)),rep("positive",length(positive)))
  stopifnot(length(train)==1266L, length(test)==422L, length(calibration)==422L,
            !length(intersect(train,query)), !anyDuplicated(query))
  message("Prepare rotation ",r," with ",length(query)," queries")
  Sigma <- cor.shrink(t(dat$Y_all[,train,drop=FALSE]),verbose=FALSE)
  eig <- eigen(Sigma,symmetric=TRUE)
  stopifnot(min(eig$values)>-1e-5)
  Y_raw <- dat$Y_all[,query,drop=FALSE]
  Y_centered <- sweep(Y_raw,2,colMeans(Y_raw),"-")
  asset <- list(rotation=r,lambda=pmax(eig$values,0),X_tilde=crossprod(eig$vectors,X_centered))
  saveRDS(asset,file.path(root,"assets",sprintf("model_%d.rds",r)),compress=FALSE)
  saveRDS(Sigma,file.path(root,"assets",sprintf("Sigma_%d.rds",r)),compress=FALSE)
  Y_tilde <- crossprod(eig$vectors,Y_centered)
  qmeta <- meta[query,]
  qmeta$evaluation_role <- query_role
  qmeta$rotation <- r
  rnaf <- list(rotation=r, data=dat$Y_all[,c(train,query),drop=FALSE],
               condition_meta=setNames(c(rep("control",length(train)),rep("query",length(query))),meta$cell_name[c(train,query)]),
               query_meta=qmeta, train_cells=meta$cell_name[train])
  saveRDS(rnaf,file.path(root,"assets",sprintf("rnaf_%d.rds",r)),compress=FALSE)
  saveRDS(eig$vectors,file.path(root,"assets",sprintf("U_%d.rds",r)),compress=FALSE)
  # Small chunks permit independent Slurm scheduling and per-cell checkpoints.
  for (start in seq.int(1L,length(query),by=10L)) {
    ids <- seq.int(start,min(start+9L,length(query)))
    task <- length(chunks)+1L
    chunk <- list(task=task,rotation=r,meta=qmeta[ids,],Y_raw=Y_raw[,ids,drop=FALSE],
                  Y_tilde=Y_tilde[,ids,drop=FALSE], y_variance=colSums(Y_centered[,ids,drop=FALSE]^2)/(nrow(dat$X)-1))
    saveRDS(chunk,file.path(root,"assets",sprintf("chunk_%04d.rds",task)),compress=FALSE)
    chunks[[task]] <- data.frame(task=task,rotation=r,n_cells=length(ids))
  }
  rm(Sigma,eig,Y_raw,Y_centered,Y_tilde,asset,rnaf,chunk); gc()
}
manifest <- do.call(rbind,chunks)
saveRDS(manifest,file.path(root,"assets","chunks.rds"))
write.csv(manifest,file.path(root,"assets","chunks.csv"),row.names=FALSE)
writeLines(as.character(nrow(manifest)),file.path(root,"assets","n_chunks.txt"))
saveRDS(list(normalization=dat$provenance,fold_seed=20260910L,positive_seed=20260912L,
             n_ntc=2110L,n_positive=14025L,training_ntc_per_rotation=1266L,
             calibration_ntc_per_rotation=422L,test_ntc_per_rotation=422L,
             created_at=Sys.time(),session=sessionInfo()),file.path(root,"assets","provenance.rds"))
message("Prepared ",nrow(manifest)," chunks")
