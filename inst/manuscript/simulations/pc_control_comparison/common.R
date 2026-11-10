stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages(library(susieR))
stopifnot(as.character(packageVersion("susieR")) == "0.16.6")
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE))))
repo_root <- normalizePath(file.path(script_dir,"..","..","..",".."))
result_root <- file.path(dirname(script_dir),"results")
rep_id <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(rep_id %in% 1:100)
sigma_grid <- c(0.1,1,4,10)
pc_method <- "PC-SuSiE (30 PCs)"
close <- function(a,b,tol=1e-8) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=tol)))
cs_metrics <- function(fit,causal) {
  cs <- fit$sets$cs
  sizes <- lengths(cs)
  false <- sum(!vapply(cs,function(x) any(x %in% causal),logical(1)))
  data.frame(power=length(intersect(unique(unlist(cs)),causal))/length(causal),
    fdr=if(length(cs)) false/length(cs) else 0,total_cs=length(cs),false_cs=false,
    mean_cs_size=if(length(sizes)) mean(sizes) else NA_real_)
}
pc_basis <- function(controls) {
  # Same gene centering/no scaling and 30-component rule as Figure 3.
  warning_messages <- character()
  pcs <- withCallingHandlers(
    irlba::prcomp_irlba(controls,n=30L,center=TRUE,scale.=FALSE,tol=1e-8,maxit=2000),
    warning=function(w) {
      if(grepl("truncation argument",conditionMessage(w),fixed=TRUE)) {
        invokeRestart("muffleWarning")
      } else {
        warning_messages <<- c(warning_messages,conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    })
  if(length(warning_messages)) stop(paste(warning_messages,collapse=" | "))
  stopifnot(max(abs(crossprod(pcs$rotation)-diag(30L))) < 1e-8)
  pcs$rotation
}
fit_pc <- function(X,y,U,causal,max_iter) {
  yp <- as.vector(y-U %*% crossprod(U,y))
  projection_error <- max(abs(crossprod(U,yp)))
  stopifnot(projection_error < 1e-7)
  warnings <- character()
  fit <- withCallingHandlers(
    susieR::susie(X,yp,L=20,standardize=FALSE,max_iter=max_iter,verbose=FALSE),
    warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
    })
  metrics <- cs_metrics(fit,causal)
  cbind(metrics,data.frame(method=pc_method,converged=isTRUE(fit$converged),
    warning_count=length(warnings),warnings=paste(unique(warnings),collapse=" | "),
    fitted_sigma2=fit$sigma2,projection_error=projection_error,
    n_controls=1000L,n_pcs=30L,susieR_version=as.character(packageVersion("susieR")),
    irlba_version=as.character(packageVersion("irlba")),baseline_reproduced=TRUE))
}
save_result <- function(rows,figure) {
  out <- file.path(result_root,paste0("figure",figure,"_pc_susie_30"))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  result <- do.call(rbind,rows)
  tmp <- tempfile(tmpdir=out)
  write.csv(result,tmp,row.names=FALSE)
  stopifnot(file.rename(tmp,file.path(out,sprintf("pc_seed%03d.csv",rep_id))))
  # Save diagnostics before failing: no figure promotion on an incomplete fit.
  stopifnot(all(result$converged))
}
