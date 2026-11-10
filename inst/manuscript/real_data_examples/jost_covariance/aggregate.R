source(file.path(Sys.getenv("JOST_COVARIANCE_ROOT"), "code/common.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
chunks <- readRDS(file.path(assets,"chunks.rds"))
meta <- readRDS(file.path(assets,"cell_manifest.rds"))
rows <- lapply(chunks$task,function(i) {
  x <- readRDS(file.path(results,sprintf("chunk_%04d.rds",i)))
  stopifnot(nrow(x)==chunks$n_cells[chunks$task==i],all(x$task==i))
  x
})
tab <- do.call(rbind,rows); tab <- tab[order(tab$cell_index),]
meta <- meta[order(meta$cell_index),]
stopifnot(nrow(tab)==16135L,!anyDuplicated(tab$cell_index),
          identical(tab$cell_name,meta$cell_name),identical(tab$cell_index,meta$cell_index),
          identical(tab$model_id,meta$model_id),identical(tab$role,meta$role),
          all(is.finite(tab$max_pip)),all(is.finite(tab$sigma2)),all(is.finite(tab$sigma_g2)))
ntc <- tab[tab$role=="NTC",]; pos <- tab[tab$role=="positive",]
stopifnot(nrow(ntc)==2110L,nrow(pos)==14025L,all(pos$rank %in% 1:4098))
baseline <- readRDS(file.path(assets,"baselines.rds"))
stopifnot(identical(ntc$cell_name,baseline$ntc$cell_name))
ntc$max_pip_susie <- baseline$ntc$max_pip_susie
ntc$max_pip_correlation <- baseline$ntc$max_pip_susieLMM
out <- file.path(root,"summary")
stopifnot(!file.exists(file.path(out,"completed.rds")))
write.csv(tab,file.path(out,"cell_summary.csv"),row.names=FALSE)
write.csv(ntc,file.path(out,"paired_ntc_summary.csv"),row.names=FALSE)
diagnostics <- do.call(rbind,lapply(split(tab,tab$role),function(x)
  data.frame(role=x$role[1],n=nrow(x),outer_converged=sum(x$outer_converged),
             susie_converged=sum(x$susie_converged),with_warnings=sum(x$n_warnings>0),
             median_outer_iterations=median(x$outer_iterations))))
write.csv(diagnostics,file.path(out,"fit_diagnostics.csv"),row.names=FALSE)
covdiag <- do.call(rbind,lapply(1:6,function(i)
  read.csv(file.path(assets,sprintf("covariance_diagnostics_%02d.csv",i)))))
write.csv(covdiag,file.path(out,"covariance_diagnostics.csv"),row.names=FALSE)

methods <- c("SuSiE","susieLMM (correlation)","susieLMM (covariance)")
values <- list(ntc$max_pip_susie,ntc$max_pip_correlation,ntc$max_pip)
summaries <- do.call(rbind,lapply(seq_along(methods),function(i)
  data.frame(method=methods[i],n=2110,mean_max_pip=mean(values[[i]]),
             median_max_pip=median(values[[i]]),fraction_max_pip_ge_0.95=mean(values[[i]]>=.95))))
write.csv(summaries,file.path(out,"ntc_max_pip_summary.csv"),row.names=FALSE)
write.csv(data.frame(method=methods,n=2110,
  fraction_any_credible_set=c(mean(baseline$ntc$n_cs_susie>0),
                             mean(baseline$ntc$n_cs_correlation>0),mean(ntc$n_cs>0))),
  file.path(out,"ntc_credible_set_comparison.csv"),row.names=FALSE)
paired <- do.call(rbind,lapply(1:2,function(i) {
  d <- ntc$max_pip-values[[i]]
  data.frame(comparator=methods[i],mean_difference=mean(d),median_difference=median(d),
             fraction_covariance_lower=mean(d<0),fraction_covariance_higher=mean(d>0))
}))
write.csv(paired,file.path(out,"paired_max_pip_differences.csv"),row.names=FALSE)
write.csv(data.frame(role=c("NTC","positive"),n=c(nrow(ntc),nrow(pos)),
  fraction_any_credible_set=c(mean(ntc$n_cs>0),mean(pos$n_cs>0)),
  fraction_known_target_recovered=c(NA_real_,mean(pos$target_recovered))),
  file.path(out,"covariance_credible_set_summary.csv"),row.names=FALSE)

topk <- baseline$topk
topk$Method[topk$Method=="susieLMM"] <- "susieLMM (correlation)"
topk <- rbind(topk,data.frame(K=1:200,Method="susieLMM (covariance)",
  Accuracy=vapply(1:200,function(k) mean(pos$rank<=k),numeric(1)),n=nrow(pos)),
  data.frame(K=1:200,Method="Random",Accuracy=(1:200)/4098,n=nrow(pos)))
write.csv(topk,file.path(out,"top_k_accuracy.csv"),row.names=FALSE)
source(file.path(root,"code/render.R"))
save_new(list(completed=Sys.time(),n_ntc=nrow(ntc),n_positive=nrow(pos),
              diagnostics=diagnostics,session=sessionInfo()),file.path(out,"completed.rds"))
print(summaries); print(paired); print(diagnostics)
message("Candidate figures saved under ",file.path(root,"figures"))
