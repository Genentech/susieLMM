stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- commandArgs(TRUE)[1]
files <- list.files(file.path(root,"pilot"),full.names=TRUE,pattern="rds$")
x <- lapply(files,readRDS)
for(z in x) {
  a<-z$models$lmm_raw; b<-z$models$lmm_raw_scaled
  cat(z$task,z$response,"max PIP change",max(abs(a$pip-b$pip)),
      "reproduced",all(z$validation),"final converged",
      all(vapply(z$models,function(m)m$converged,TRUE)),"\n")
}
for(m in names(x[[1]]$models)) {
  cat(m,"outer failures",sum(vapply(x,function(z)isFALSE(z$models[[m]]$outer_converged),TRUE)),
      "max prior",max(unlist(lapply(x,function(z)z$models[[m]]$prior_variance))),"\n")
}
