root <- Sys.getenv("JOST_COMPARISON_ROOT")
stopifnot(nzchar(root),nzchar(Sys.getenv("SLURM_JOB_ID")))
threshold_for <- function(scores,budget) {
  stopifnot(!anyNA(scores),budget>=0,budget<=1,length(scores)>0)
  candidates <- c(-Inf,sort(unique(scores[is.finite(scores)])),Inf)
  rates <- vapply(candidates,function(t) mean(scores>t),numeric(1))
  candidates[which(rates<=budget)[1]]
}
atomic_save <- function(object,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(tmpdir=dirname(path),fileext=".rds")
  saveRDS(object,tmp)
  if (!file.rename(tmp,path)) stop("Cannot save ",path)
}
capture_fit <- function(fun) {
  warnings <- character()
  started <- proc.time()[["elapsed"]]
  value <- withCallingHandlers(fun(),warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value=value,warnings=unique(warnings),seconds=proc.time()[["elapsed"]]-started)
}
init_arg <- function(fit) {
  if(is.null(fit)) return(list())
  if("model_init" %in% names(formals(susieR::susie))) list(model_init=fit) else list(s_init=fit)
}

# Same ELBO updates as the package, using a once-per-rotation eigendecomposition.
fit_rotated <- function(X_tilde,X_tilde_sq,lambda,y_tilde,y_variance,
                        max_outer_iter=100L,final_max_iter=100L) {
  n <- nrow(X_tilde); delta <- 0; sigma2 <- y_variance/2; sigma_g2 <- 0
  s_fit <- NULL; outer_converged <- FALSE
  objective <- function(delta,et_sq,tau) {
    d <- 1+delta*lambda
    s <- sum((et_sq+tau)/d)/n
    if(s<=0) return(Inf)
    n*log(s)+sum(log(d))
  }
  for(iter in seq_len(max_outer_iter)) {
    w <- 1/sqrt(sigma2*(1+delta*lambda))
    s_fit <- suppressMessages(suppressWarnings(do.call(susieR::susie,c(list(
      X=X_tilde*w,y=y_tilde*w,L=20L,estimate_residual_variance=FALSE,
      residual_variance=1,estimate_prior_variance=TRUE,max_iter=1L,
      intercept=FALSE,standardize=FALSE),init_arg(s_fit)))))
    residual <- y_tilde-as.vector(X_tilde%*%coef(s_fit)[-1L])
    fitted <- X_tilde%*%t(s_fit$alpha*s_fit$mu)
    tau <- pmax(as.vector(X_tilde_sq%*%colSums(s_fit$alpha*s_fit$mu2))-rowSums(fitted^2),0)
    opt <- optimize(objective,c(0,1000000),et_sq=residual^2,tau=tau)
    delta_new <- opt$minimum
    s2_new <- max(sum((residual^2+tau)/(1+delta_new*lambda))/n,1e-8)
    sg2_new <- delta_new*s2_new
    changes <- c(abs(s2_new-sigma2)/max(sigma2,1e-8),abs(sg2_new-sigma_g2)/max(sigma_g2,1e-8))
    sigma2 <- s2_new; sigma_g2 <- sg2_new; delta <- delta_new
    if(Sys.getenv("JOST_FIT_TRACE","0")=="1") message("Outer ",iter,": sigma2=",signif(sigma2,5),
      " sigma_g2=",signif(sigma_g2,5)," relative change=",signif(max(changes),4))
    if(all(changes<1e-4)) {outer_converged <- TRUE; break}
  }
  w <- 1/sqrt(sigma2*(1+delta*lambda))
  fit <- suppressMessages(do.call(susieR::susie,c(list(
    X=X_tilde*w,y=y_tilde*w,L=20L,estimate_residual_variance=FALSE,
    residual_variance=1,max_iter=final_max_iter,intercept=FALSE,standardize=FALSE),init_arg(s_fit))))
  list(model=fit,sigma2=sigma2,sigma_g2=sigma_g2,outer_converged=outer_converged,
       outer_iterations=iter)
}
sets_from_susie <- function(fit,genes) {
  sets <- fit$sets$cs
  if(is.null(sets) || !length(sets)) return(list(sets=list(),lbf=numeric()))
  index <- fit$sets$cs_index
  stopifnot(length(index)==length(sets), all(index>=1),all(index<=length(fit$lbf)))
  list(sets=lapply(sets,function(s) genes[s]),lbf=as.numeric(fit$lbf[index]))
}
sets_from_rnaf <- function(answer) {
  if(identical(answer[[1]],"unassigned")) return(list(sets=list(),lbf=numeric()))
  sets <- lapply(strsplit(answer[[1]],";",fixed=TRUE)[[1]],function(x) strsplit(x,",",fixed=TRUE)[[1]])
  # Match the two-decimal log Bayes factors exposed by the released wrapper.
  lbf <- round(as.numeric(answer[[2]]),2)
  stopifnot(length(sets)==length(lbf), !anyNA(lbf))
  list(sets=sets,lbf=lbf)
}
record_summary <- function(meta,method,sets,lbf,extra=list()) {
  stopifnot(length(sets)==length(lbf),!anyNA(lbf))
  hit <- vapply(sets,function(x) meta$true_gene %in% x,logical(1))
  c(list(cell_index=meta$cell_index,cell_name=meta$cell_name,true_gene=meta$true_gene,
         guide=meta$guide,rotation=meta$rotation,evaluation_role=meta$evaluation_role,
         method=method,sets=sets,lbf=lbf,default_assigned=length(sets)>0,
         default_target_recovered=any(hit),max_lbf=if(length(lbf)) max(lbf) else -Inf,
         target_lbf=if(any(hit)) max(lbf[hit]) else -Inf),extra)
}
