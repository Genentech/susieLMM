#!/usr/bin/env Rscript
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
repo <- normalizePath(file.path(script_dir,"../../../.."))
out <- file.path(script_dir,"summary")
dir.create(out,showWarnings=FALSE)
methods <- c("SuSiE","susieLMM","RNA Fingerprinting")
colors <- c("SuSiE"="#e66101","susieLMM"="#1f78b4","RNA Fingerprinting"="#1b9e77")
records <- list(); expected <- list()
for(r in 1:5) {
  meta <- readRDS(file.path(root,"assets",sprintf("rnaf_%d.rds",r)))$query_meta
  expected[[r]] <- meta
  batches <- parallel::mclapply(seq_len(nrow(meta)),function(j) {
    suffix <- sprintf("rotation_%d_cell_%05d.rds",r,meta$cell_index[j])
    a <- readRDS(file.path(root,"raw",suffix))
    b <- readRDS(file.path(root,"rnaf",suffix))
    stopifnot(identical(a$susieR_version,"0.16.6"),identical(a$susieLMM_version,"0.0.18"),
              identical(b$source_commit,"4004c8d04c41cdccff22b982411121cc574d5ed1"))
    batch <- c(a$results,list(b$summary))
    stopifnot(length(batch)==3L,setequal(vapply(batch,`[[`,character(1),"method"),methods))
    for(z in batch) {
      stopifnot(identical(z$cell_name,meta$cell_name[j]),identical(z$evaluation_role,meta$evaluation_role[j]),
                length(z$sets)==length(z$lbf),!anyNA(z$lbf),!anyDuplicated(unlist(lapply(z$sets,paste,collapse=","))))
    }
    batch
  },mc.cores=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","1")),mc.set.seed=FALSE)
  stopifnot(!any(vapply(batches,inherits,logical(1),"try-error")))
  records <- c(records,unlist(batches,recursive=FALSE))
  message("Validated saved outputs for rotation ",r,": ",nrow(meta)," queries per method")
}
tab <- do.call(rbind,lapply(records,function(z) data.frame(
  method=z$method,rotation=z$rotation,cell_index=z$cell_index,role=z$evaluation_role,
  target=z$true_gene,guide=z$guide,max_lbf=z$max_lbf,target_lbf=z$target_lbf,
  assigned=z$default_assigned,recovered=z$default_target_recovered,
  n_sets=length(z$sets),n_genes=length(unique(unlist(z$sets))),
  converged=z$converged,retried=isTRUE(z$retried),n_warnings=length(z$warnings),seconds=z$seconds,
  stringsAsFactors=FALSE)))
stopifnot(!anyDuplicated(tab[c("method","rotation","cell_index")]))
counts <- as.data.frame(table(tab$method,tab$role))
names(counts) <- c("method","role","n")
stopifnot(all(counts$n[counts$role=="test_ntc"]==2110L),
          all(counts$n[counts$role=="calibration"]==2110L),
          all(counts$n[counts$role=="positive"]==14025L))
write.csv(counts,file.path(out,"evaluation_counts.csv"),row.names=FALSE)
diagnostics <- aggregate(cbind(n_fits=rep(1,nrow(tab)),n_nonconverged=as.integer(!tab$converged),
                                n_warned=as.integer(tab$n_warnings>0),n_retried=as.integer(tab$retried),seconds=tab$seconds),
                         tab[c("method","role")],sum)
write.csv(diagnostics,file.path(out,"fit_diagnostics.csv"),row.names=FALSE)
if(any(!tab$converged)) {
  write.csv(tab[!tab$converged,],file.path(root,"nonconverged.csv"),row.names=FALSE)
  stop("Nonconverged fits require review; see scratch nonconverged.csv")
}
# Strict exceedance resolves ties conservatively. -Inf retains default sets;
# absent sets have score -Inf and remain unassigned at every threshold.
budgets <- c(-1,0,seq(0.005,0.15,by=0.005))
thresholds <- list(); decisions <- list()
for(m in methods) for(b in budgets) {
  idx <- which(tab$method==m & tab$role!="calibration")
  d <- tab[idx,]
  d$budget <- b
  d$threshold <- NA_real_
  for(r in 1:5) {
    cal <- tab[tab$method==m & tab$rotation==r & tab$role=="calibration",]
    threshold <- if(b<0) -Inf else threshold_for(cal$max_lbf,b)
    d$threshold[d$rotation==r] <- threshold
    thresholds[[length(thresholds)+1]] <- data.frame(method=m,rotation=r,budget=b,threshold=threshold,
                                                     calibration_rate=mean(cal$max_lbf>threshold))
  }
  d$assigned <- d$max_lbf>d$threshold
  d$recovered <- d$target_lbf>d$threshold
  decisions[[length(decisions)+1]] <- d
}
decision <- do.call(rbind,decisions)
write.csv(do.call(rbind,thresholds),file.path(out,"calibration_thresholds.csv"),row.names=FALSE)
summarize <- function(d) {
  ntc <- d[d$role=="test_ntc",]; pos <- d[d$role=="positive",]
  per_target <- tapply(pos$recovered,pos$target,mean)
  data.frame(method=d$method[1],budget=d$budget[1],ntc_n=nrow(ntc),ntc_assigned=sum(ntc$assigned),
    ntc_rate=mean(ntc$assigned),positive_n=nrow(pos),positive_assigned=sum(pos$assigned),
    recovered=sum(pos$recovered),recovery=mean(pos$recovered),macro_recovery=mean(per_target),
    n_targets=length(per_target))
}
summary <- do.call(rbind,lapply(split(decision,interaction(decision$method,decision$budget,drop=TRUE)),summarize))
summary$method <- factor(summary$method,levels=methods)
summary <- summary[order(summary$method,summary$budget),]
write.csv(summary,file.path(out,"operating_points.csv"),row.names=FALSE)
defaults <- summary[summary$budget<0,]
write.csv(defaults,file.path(out,"default_summary.csv"),row.names=FALSE)
fold_summary <- aggregate(cbind(assigned=as.integer(tab$assigned),recovered=as.integer(tab$recovered)),
                           tab[c("method","rotation","role")],mean)
write.csv(fold_summary,file.path(out,"default_by_fold.csv"),row.names=FALSE)
per_target <- aggregate(cbind(recovered=as.integer(tab$recovered[tab$role=="positive"]),
                              assigned=as.integer(tab$assigned[tab$role=="positive"])),
                         tab[tab$role=="positive",c("method","target")],mean)
write.csv(per_target,file.path(out,"default_by_target.csv"),row.names=FALSE)
size_rows <- lapply(records,function(z) {
  if(z$evaluation_role!="positive" || !length(z$sets)) return(NULL)
  data.frame(method=z$method,size=lengths(z$sets))
})
sizes <- do.call(rbind,size_rows)
sizes$method <- factor(sizes$method,levels=methods)
size_summary <- do.call(rbind,lapply(split(sizes,sizes$method),function(d) data.frame(
  method=d$method[1],n_sets=nrow(d),median=median(d$size),q25=unname(quantile(d$size,.25)),
  q75=unname(quantile(d$size,.75)),mean=mean(d$size),maximum=max(d$size))))
write.csv(size_summary,file.path(out,"credible_set_sizes.csv"),row.names=FALSE)

size_distribution <- aggregate(list(n_sets=rep(1L,nrow(sizes))),sizes[c("method","size")],sum)
size_distribution <- size_distribution[order(size_distribution$method,size_distribution$size),]
size_distribution$cumulative <- ave(size_distribution$n_sets,size_distribution$method,
                                    FUN=function(x) cumsum(x)/sum(x))
write.csv(size_distribution,file.path(out,"credible_set_size_distribution.csv"),row.names=FALSE)
atomic_save(records,file.path(root,"evaluation_records.rds"))
source(file.path(script_dir,"plot.R"),local=TRUE)
atomic_save(list(summary=summary,diagnostics=diagnostics,sizes=size_summary,session=sessionInfo()),file.path(root,"aggregation.rds"))
message("Figure 5 and aggregate tables written")
