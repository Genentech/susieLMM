stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
base <- "/cv/scratch/u/chub9/susielmm/jost_crossfit"
for (p in c("susieR", "susieLMM", "corpcor")) {
  cat(p, as.character(packageVersion(p)), find.package(p), "\n")
}
for (name in c("assets/crossfit_metadata.rds", "assets/ntc_fold_manifest.rds",
               "assets/rotated_fold_01.rds", "output/result_chunk_0001.rds")) {
  x <- readRDS(file.path(base, name))
  cat("\nFILE", name, "\n")
  if (grepl("metadata", name)) str(x, max.level=2) else str(x, max.level=1)
  rm(x); gc()
}
d <- readRDS(file.path(base, "data/jost_data.rds"))
cat("\nDATA\n"); str(d, max.level=1)
cat("\nPROVENANCE\n"); str(d$provenance, max.level=3)
cat("\nMETA\n"); str(d$cell_meta, max.level=1)
cat("\nLIBS\n"); print(.libPaths())
