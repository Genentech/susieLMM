# Extend the displayed RMS=.5 comparison to h=0,.1,...,.9.
args <- commandArgs(TRUE)
stage <- args[1]; run <- normalizePath(args[2]); base <- normalizePath(args[3])
source(file.path(run, "code", "perturb_common.R"))
methods <- c("pearson", "susie", "control_cov")
h_grid <- (0:9)/10
key <- function(d) paste(d$kind, d$target, d$rep, d$amplitude, sep = ":")
if (stage == "prepare") {
  original <- readRDS(file.path(base, "config.rds"))
  reps <- original$reps; seed <- original$seed
  stopifnot(reps == 200, seed == 20261023)
  x <- original$X; sigma <- original$Sigma
  # Preserve the original RNG draw order, including separate network and
  # independent draws for training, calibration, test nulls, and positives.
  set.seed(seed)
  noise <- function(n) list(network = matrix(rnorm(n*30), n) %*% chol(sigma),
                            independent = matrix(rnorm(n*30), n))
  training <- noise(1000); calibration <- noise(1000); null <- noise(1000)
  positive <- noise(30*reps)
  mix <- function(pair,h) sqrt(h)*pair$network + sqrt(1-h)*pair$independent
  positive_meta <- expand.grid(rep=seq_len(reps), target=1:30)
  beta <- .5*sqrt(30)/sqrt(colSums(x^2))
  signal <- t(x[,positive_meta$target,drop=FALSE])*beta[positive_meta$target]
  stopifnot(max(abs(sqrt(rowMeans(signal^2))-.5)) < 1e-12)
  metadata <- list(); diagnostics <- list(); n <- 0L
  for (h in h_grid) {
    estimated <- corpcor::cov.shrink(mix(training,h),verbose=FALSE)
    true <- h*sigma+(1-h)*diag(30)
    obj <- list(X=x,Sigma=sigma,true=true,estimated=estimated,
                W_estimated=whitener(estimated))
    stopifnot(max(abs(obj$W_estimated %*% estimated %*% t(obj$W_estimated)-diag(30))) < 1e-10)
    meta <- rbind(data.frame(kind="calibration",target=0L,rep=1:1000,amplitude=0,h=h),
                  data.frame(kind="null",target=0L,rep=1:1000,amplitude=0,h=h),
                  data.frame(kind="positive",target=positive_meta$target,
                             rep=positive_meta$rep,amplitude=.5,h=h))
    meta$id <- seq_len(nrow(meta))+n; n <- n+nrow(meta)
    obj$meta <- meta
    obj$Y <- rbind(mix(calibration,h),mix(null,h),signal+mix(positive,h))
    query_error <- covariance_error <- NA_real_
    if (h %in% c(0,.5,.8)) {
      prior <- readRDS(file.path(base,paste0("input_h",h,".rds")))
      ix <- match(key(meta),key(prior$meta)); stopifnot(!anyNA(ix))
      query_error <- max(abs(obj$Y-prior$Y[ix,]))
      covariance_error <- max(abs(estimated-prior$estimated))
      stopifnot(query_error < 1e-12,covariance_error < 1e-12)
    }
    saveRDS(obj,file.path(run,paste0("input_h",h,".rds")))
    metadata[[as.character(h)]] <- meta
    diagnostics[[as.character(h)]] <- data.frame(h=h,original_query_error=query_error,
        original_covariance_error=covariance_error,shrinkage=attr(estimated,"lambda"),
        relative_covariance_error=norm(estimated-true,"F")/norm(true,"F"))
  }
  write.csv(do.call(rbind,metadata),file.path(run,"queries.csv"),row.names=FALSE)
  write.csv(do.call(rbind,diagnostics),file.path(run,"input_checks.csv"),row.names=FALSE)
  saveRDS(list(reps=reps,seed=seed,methods=methods,h_grid=h_grid,amplitude=.5,
               original_run=base),file.path(run,"config.rds"))
  writeLines(capture.output(sessionInfo()),file.path(run,"sessionInfo.txt"))
  writeLines("Paired inputs and original h=0,.5,.8 reproduction verified.",file.path(run,"PREPARED"))
  cat("Prepared",n,"queries.\n")
} else if (stage == "aggregate") {
  meta <- read.csv(file.path(run,"queries.csv"))
  files <- sort(list.files(file.path(run,"chunks"),pattern="^chunk_[0-9]+[.]rds$",full.names=TRUE))
  parts <- lapply(files,readRDS)
  results <- do.call(rbind,lapply(parts,`[[`,"records"))
  scores <- do.call(rbind,lapply(parts,`[[`,"scores"))
  stopifnot(nrow(results)==nrow(meta)*length(methods),nrow(scores)==nrow(results),
            !anyDuplicated(paste(results$id,results$method)),
            setequal(unique(results$method),methods))
  for (method in methods) stopifnot(setequal(results$id[results$method==method],meta$id))
  stopifnot(all(is.finite(scores)))
  status <- do.call(rbind,lapply(split(results,list(results$h,results$method),drop=TRUE),function(z)
    data.frame(h=z$h[1],method=z$method[1],n=nrow(z),invalid=sum(!z$valid),
               retries=sum(z$retry),warnings=sum(nchar(z$warning)>0),errors=sum(nchar(z$error)>0))))
  write.csv(status,file.path(run,"fit_status.csv"),row.names=FALSE)
  stopifnot(all(results$valid))
  write.csv(results,file.path(run,"query_results.csv"),row.names=FALSE)
  saveRDS(list(results=results,scores=scores),file.path(run,"all_results.rds"))
  rows <- list()
  for (h in h_grid) for (method in methods) {
    z <- results[results$h==h & results$method==method,]
    cal <- z[z$kind=="calibration",]; null <- z[z$kind=="null",]; pos <- z[z$kind=="positive",]
    stopifnot(nrow(cal)==1000,nrow(null)==1000,nrow(pos)==6000)
    cutoff <- sort(cal$score)[ceiling((nrow(cal)+1)*.95)]
    rows[[length(rows)+1]] <- data.frame(h=h,method=method,amplitude=.5,n_positive=nrow(pos),
       top1_accuracy=mean(pos$correct),correct_call_rate_05=mean(pos$correct & pos$score>cutoff),
       null_call_rate_05=mean(null$score>cutoff),cutoff=cutoff,
       null_any_cs=if(method=="pearson") NA_real_ else mean(null$ncs>0))
  }
  metrics <- do.call(rbind,rows)
  write.csv(metrics,file.path(run,"metrics.csv"),row.names=FALSE)
  # Per-query agreement at old grid points, rather than only similar averages.
  old <- read.csv(file.path(base,"query_results.csv"))
  old <- old[old$method %in% methods & (old$kind!="positive" | old$amplitude==.5),]
  current <- results[results$h %in% c(0,.5,.8),]
  match_key <- function(d) paste(d$h,d$method,key(d),sep=":")
  ix <- match(match_key(current),match_key(old)); stopifnot(!anyNA(ix),length(ix)==nrow(old))
  old <- old[ix,]
  agreement <- data.frame(records=nrow(current),max_score_error=max(abs(current$score-old$score)),
       unequal_top=sum(current$top!=old$top),unequal_cs_count=sum(current$ncs!=old$ncs),
       unequal_recovery=sum(current$recovery!=old$recovery))
  write.csv(agreement,file.path(run,"original_result_checks.csv"),row.names=FALSE)
  stopifnot(agreement$max_score_error < 1e-8,agreement$unequal_top==0,
            agreement$unequal_cs_count==0,agreement$unequal_recovery==0)
  previous_metrics <- read.csv(file.path(base,"metrics.csv"))
  previous_metrics <- previous_metrics[previous_metrics$method %in% methods & previous_metrics$amplitude==.5,]
  for (i in seq_len(nrow(previous_metrics))) {
    a <- previous_metrics[i,]; b <- metrics[metrics$h==a$h & metrics$method==a$method,]
    for (field in c("top1_accuracy","correct_call_rate_05","null_call_rate_05"))
      stopifnot(abs(a[[field]]-b[[field]]) < 1e-12)
  }
  colors <- c(pearson="#888888",susie="#CD6352",control_cov="#267B92")
  draw <- function() {
    par(mfrow=c(1,2),mar=c(4.5,4.5,3.3,1),oma=c(3.3,0,2.2,0),mgp=c(2.7,.7,0),las=1)
    for (metric in c("top1_accuracy","correct_call_rate_05")) {
      plot(NA,xlim=c(0,.9),ylim=c(0,100),xaxt="n",xlab="Network fraction of residual variance (h)",
           ylab="Percent",main=if(metric=="top1_accuracy") "A   Top-ranked target is correct" else
           "B   Correct call at calibrated threshold",cex.main=.95)
      axis(1,at=h_grid,labels=sprintf("%.1f",h_grid),cex.axis=.9)
      for (method in methods) {
        z <- metrics[metrics$method==method,]; z <- z[order(z$h),]
        lines(z$h,100*z[[metric]],col=colors[method],lwd=2.5,type="b",pch=16,cex=.8)
      }
      if(metric=="correct_call_rate_05") mtext("5% calibration target; held-out null rates reported separately",side=3,line=.3,cex=.7)
    }
    mtext("Single-gene perturbations: signal RMS 0.5, average noise variance 1",outer=TRUE,line=.7,font=2,cex=1.05)
    par(oma=c(0,0,0,0),fig=c(0,1,0,.09),new=TRUE,mar=c(0,0,0,0));plot.new()
    legend("center",legend=method_labels[methods],col=colors[methods],lwd=2.5,pch=16,ncol=3,bty="n",cex=.95)
  }
  pdf(file.path(run,"figures/perturbation_fine_grid.pdf"),width=11,height=5.2,useDingbats=FALSE)
  draw();dev.off()
  png(file.path(run,"figures/perturbation_fine_grid.png"),width=11,height=5.2,units="in",res=200,type="cairo")
  draw();dev.off()
  writeLines("Complete valid fits; original grid points reproduced; fine-grid figure rendered.",file.path(run,"AGGREGATED"))
  print(metrics);print(agreement);print(status)
} else stop("Unknown stage")
