#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages(library(susieR))
stopifnot(as.character(packageVersion("susieR")) == "0.16.6")
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
source(file.path(script_dir, "simulation.R"))
seed <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(seed %in% 1:100)
result_root <- file.path(dirname(dirname(script_dir)), "results")
baseline_root <- file.path(result_root, "figure3_susier0166")
output_dir <- file.path(result_root, "figure3_pc_susie_30")
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
rows <- list()
number_tag <- function(x) gsub("[.]", "p", as.character(x))
for (q in c(0.05, 0.10)) {
  nuisance_probability <- q
  basis <- reference_controls <- NULL
  for (effect in c("weak", "moderate")) {
    beta_range <- switch(effect, weak=c(0.20,0.50), moderate=c(0.40,0.70))
    for (sg in c(0.1, 1, 4, 10)) {
      arguments <- list(seed=seed, sigma_g2=sg, sigma_e2=1)
      sim <- simulate_condition()
      baseline <- read.csv(file.path(baseline_root, if(q==0.05) "p005" else "p010",
        sprintf("unified_program_seed%03d_%s_sg%s.csv", seed, effect, number_tag(sg))))
      old <- baseline[baseline$method == "SuSiE", ]
      stopifnot(nrow(old)==1, old$susieR_version=="0.16.6")
      close <- function(a,b,tol=1e-7) stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=tol)))
      close(length(sim$nuisance_aligned), old$n_nuisance_aligned)
      close(sum(sim$causal %in% sim$nuisance_aligned), old$n_causal_nuisance)
      close(sim$query_estimate_kernel_cosine, old$query_estimate_kernel_cosine)
      close(sim$empirical_design_query_kernel_cosine, old$empirical_design_query_kernel_cosine)
      close(sim$shrinkage_intensity, old$shrinkage_intensity)
      # Refit ordinary SuSiE as an input/RNG pairing check for every condition.
      plain <- susieR::susie(sim$X, sim$y, L=L, max_iter=500, verbose=FALSE)
      old_metrics <- get_metrics(plain, sim$causal, sim$null_nuisance)
      for (field in names(old_metrics)) close(old_metrics[[field]], old[[field]], 1e-6)
      close(plain$sigma2, old$fitted_sigma2, 1e-6)
      stopifnot(isTRUE(plain$converged))
      if (is.null(basis)) {
        reference_controls <- sim$controls
        # Gene-centered, unscaled control PCA, as in the chemical comparison.
        # Separate seed changes neither generated data nor fitted baseline.
        set.seed(300000L + seed)
        pcs <- irlba::prcomp_irlba(sim$controls, n=30L, center=TRUE, scale.=FALSE,
                                 tol=1e-8, maxit=2000)
        basis <- pcs$rotation
        stopifnot(max(abs(crossprod(basis)-diag(30))) < 1e-8)
      } else stopifnot(identical(sim$controls, reference_controls))
      # Simulated query baseline mean is zero: apply only the PC projection.
      y_pc <- as.vector(sim$y - basis %*% crossprod(basis, sim$y))
      projection_error <- max(abs(crossprod(basis, y_pc)))
      stopifnot(projection_error < 1e-7)
      warning_messages <- character()
      started <- proc.time()[["elapsed"]]
      fit <- withCallingHandlers(
        susieR::susie(sim$X, y_pc, L=L, max_iter=500, verbose=FALSE),
        warning=function(w) {
          warning_messages <<- c(warning_messages, conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      elapsed <- proc.time()[["elapsed"]] - started
      metrics <- get_metrics(fit, sim$causal, sim$null_nuisance)
      cs_sizes <- lengths(fit$sets$cs)
      rows[[length(rows)+1L]] <- cbind(data.frame(
        seed=seed, nuisance_probability=q, effect_profile=effect, sigma_g2=sg,
        method="PC-SuSiE (30 PCs)", n_pcs=30L, n_controls=n_controls, L=L,
        susieR_version=as.character(packageVersion("susieR")),
        irlba_version=as.character(packageVersion("irlba")),
        converged=isTRUE(fit$converged), warning_count=length(warning_messages),
        warnings=paste(unique(warning_messages),collapse=" | "),
        elapsed_seconds=elapsed, baseline_reproduced=TRUE,
        projection_error=projection_error,
        mean_cs_size=if(length(cs_sizes)) mean(cs_sizes) else NA_real_,
        max_cs_size=if(length(cs_sizes)) max(cs_sizes) else 0,
        fitted_sigma2=fit$sigma2), metrics)
      message(sprintf("seed=%d q=%.2f %s sg=%g: power=%.3f FDR=%.3f converged=%s",
        seed,q,effect,sg,metrics$power,metrics$fdr,fit$converged))
    }
  }
}
result <- do.call(rbind,rows)
stopifnot(nrow(result)==16L)
tmp <- tempfile(tmpdir=output_dir)
write.csv(result,tmp,row.names=FALSE)
stopifnot(file.rename(tmp,file.path(output_dir,sprintf("pc_seed%03d.csv",seed))))
