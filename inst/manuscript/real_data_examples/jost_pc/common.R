stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- Sys.getenv("JOST_PC_ROOT")
stopifnot(nzchar(root), dir.exists(root))
.libPaths(c(file.path(root,"Rlib"),.libPaths()))
stopifnot(as.character(packageVersion("susieR"))=="0.16.6")
base <- "/cv/scratch/u/chub9/susielmm/jost_crossfit"
assets <- file.path(root,"assets")
results <- file.path(root,"results")
save_new <- function(x,path) {
  if(file.exists(path)) stop("Refusing to overwrite ",path)
  tmp <- tempfile(tmpdir=dirname(path),fileext=".rds")
  saveRDS(x,tmp,compress=FALSE)
  stopifnot(file.rename(tmp,path))
}
capture_fit <- function(X,y,max_iter) {
  warnings <- character()
  started <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(susieR::susie(X,y,L=20L,standardize=TRUE,
    intercept=TRUE,max_iter=max_iter,verbose=FALSE),warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")
    })
  list(fit=fit,warnings=unique(warnings),seconds=proc.time()[["elapsed"]]-started)
}
