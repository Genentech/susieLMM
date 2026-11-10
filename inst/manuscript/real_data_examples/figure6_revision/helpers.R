# Keep the installed algorithm intact, replacing only two response-independent
# matrix calculations with precomputed values. Inner standardize=FALSE stays.
cached_lmm <- function(dat) {
  fn <- susieLMM::susieLMM
  cache_env <- new.env(parent=environment(fn))
  cache_env$.cache_eig <- dat$eig
  cache_env$.cache_xt <- dat$X_tilde
  cache_env$.cache_sd <- dat$X_sd
  replacements <- 0L
  walk <- function(x) {
    if (is.call(x) && identical(x, quote(eigen(Sigma, symmetric = TRUE)))) {
      replacements <<- replacements + 1L
      return(quote(.cache_eig))
    }
    if (is.call(x) && identical(x, quote(t(U) %*% X))) {
      replacements <<- replacements + 1L
      return(quote(if (standardize) sweep(.cache_xt,2,.cache_sd,"/") else .cache_xt))
    }
    if (is.call(x) || is.expression(x)) {
      for (i in seq_along(x)) if (!identical(x[[i]],quote(expr=))) x[i] <- list(walk(x[[i]]))
    }
    x
  }
  body(fn) <- walk(body(fn))
  stopifnot(replacements == 2L)
  environment(fn) <- cache_env
  fn
}

capture_run <- function(expr) {
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  value <- withCallingHandlers(expr,warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value=value,warnings=unique(warnings),elapsed=proc.time()[["elapsed"]]-start)
}

summarize_fit <- function(run, lmm=FALSE, gene_names) {
  value <- run$value
  fit <- if (lmm) value$model else value
  cs <- fit$sets$cs
  if (is.null(cs)) cs <- list()
  result <- list(cs=lapply(cs,function(i)sort(gene_names[i])),
    pip=setNames(fit$pip,gene_names),
    beta=setNames(if (lmm)value$beta else as.numeric(stats::coef(fit)[-1]),gene_names),
    lbf=fit$lbf,cs_lbf=fit$lbf[fit$sets$cs_index],cs_index=fit$sets$cs_index,cs_purity=fit$sets$purity,
    prior_variance=fit$V,conditional_sigma2=fit$sigma2,
    converged=isTRUE(fit$converged),niter=fit$niter,
    elapsed=run$elapsed,warnings=run$warnings)
  if(lmm) {
    history <- value$history
    last <- tail(history,2)
    outer_converged <- if(nrow(last)==2) {
      all(abs(unlist(last[2,c("sigma2","sigma_g2")])-unlist(last[1,c("sigma2","sigma_g2")])) /
          pmax(unlist(last[1,c("sigma2","sigma_g2")]),1e-8) < 1e-4)
    } else NA
    result <- c(result,list(sigma2=value$sigma2,sigma_g2=value$sigma_g2,
      history=history,outer_converged=outer_converged,
      at_boundary=value$sigma_g2/value$sigma2 > .99e6))
  }
  result
}

format_cs <- function(cs) {
  if(!length(cs)) return("")
  paste(sort(vapply(cs,function(x)paste0("(",paste(sort(x),collapse=" | "),")"),"")),
        collapse="; ")
}
