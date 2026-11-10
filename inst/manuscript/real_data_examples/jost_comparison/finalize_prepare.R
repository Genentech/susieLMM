#!/usr/bin/env Rscript
root <- Sys.getenv("JOST_COMPARISON_ROOT")
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")),nzchar(root))
meta <- readRDS(file.path(root,"assets","cell_manifest.rds"))
parts <- lapply(1:5,function(r) {
  asset <- readRDS(file.path(root,"assets",sprintf("rnaf_%d.rds",r)))
  stopifnot(nrow(asset$query_meta)==844+sum(meta$role=="positive" & meta$fold==r,na.rm=TRUE))
  n <- nrow(asset$query_meta)
  data.frame(rotation=r,n_cells=pmin(10L,n-seq.int(0L,n-1L,by=10L)))
})
manifest <- do.call(rbind,parts)
manifest$task <- seq_len(nrow(manifest))
manifest <- manifest[c("task","rotation","n_cells")]
stopifnot(all(file.exists(file.path(root,"assets",sprintf("chunk_%04d.rds",manifest$task)))))
saveRDS(manifest,file.path(root,"assets","chunks.rds"))
write.csv(manifest,file.path(root,"assets","chunks.csv"),row.names=FALSE)
writeLines(as.character(nrow(manifest)),file.path(root,"assets","n_chunks.txt"))
dat <- readRDS("/cv/scratch/u/chub9/susielmm/jost_crossfit/data/jost_data.rds")
saveRDS(list(normalization=dat$provenance,fold_seed=20260910L,positive_seed=20260912L,
             n_ntc=2110L,n_positive=14025L,training_ntc_per_rotation=1266L,
             calibration_ntc_per_rotation=422L,test_ntc_per_rotation=422L,
             created_at=Sys.time(),session=sessionInfo()),file.path(root,"assets","provenance.rds"))
message("Validated preparation of ",nrow(manifest)," chunks")
