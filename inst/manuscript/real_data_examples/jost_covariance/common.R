stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- Sys.getenv("JOST_COVARIANCE_ROOT")
stopifnot(nzchar(root), dir.exists(root))
.libPaths(c(file.path(root, "Rlib"), .libPaths()))
base <- "/cv/scratch/u/chub9/susielmm/jost_crossfit"
assets <- file.path(root, "assets")
results <- file.path(root, "results")
Sys.setenv(JOST_COMPARISON_ROOT=root)
source(file.path(root, "code/fit_cached.R"))
save_new <- function(value, path) {
  if (file.exists(path)) stop("Refusing to replace existing output: ", path)
  temporary <- tempfile(tmpdir=dirname(path), fileext=".rds")
  saveRDS(value, temporary, compress=FALSE)
  stopifnot(file.rename(temporary, path))
}
check_versions <- function() {
  stopifnot(as.character(packageVersion("susieR")) == "0.16.6",
            as.character(packageVersion("susieLMM")) == "0.0.18",
            as.character(packageVersion("corpcor")) == "1.6.10")
}
check_versions()
