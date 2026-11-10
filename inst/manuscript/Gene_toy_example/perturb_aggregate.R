args <- commandArgs(TRUE)
run_dir <- normalizePath(args[1])
source(file.path(run_dir, "code", "perturb_common.R"))
config <- readRDS(file.path(run_dir, "config.rds"))
meta <- read.csv(file.path(run_dir, "queries.csv"))
plot_only <- length(args) > 1 && args[2] == "--plot-only"
if (!plot_only) {
files <- sort(list.files(file.path(run_dir, "chunks"), pattern = "^chunk_[0-9]+[.]rds$", full.names = TRUE))
parts <- lapply(files, readRDS)
results <- do.call(rbind, lapply(parts, `[[`, "records"))
scores <- do.call(rbind, lapply(parts, `[[`, "scores"))
stopifnot(nrow(results) == nrow(meta) * length(methods), nrow(scores) == nrow(results),
          !anyDuplicated(paste(results$id, results$method)))
stopifnot(setequal(unique(results$id), meta$id), setequal(unique(results$method), methods))
for (method in methods) stopifnot(setequal(results$id[results$method == method], meta$id))
ord <- order(results$id, match(results$method, methods))
results <- results[ord, ]; scores <- scores[ord, ]
rownames(results) <- NULL
write.csv(results, file.path(run_dir, "query_results.csv"), row.names = FALSE)
saveRDS(list(results = results, scores = scores), file.path(run_dir, "all_results.rds"))
fit_status <- do.call(rbind, lapply(split(results, list(results$method, results$h), drop = TRUE), function(z) {
  data.frame(method = z$method[1], h = z$h[1], n = nrow(z), invalid = sum(!z$valid),
             retries = sum(z$retry, na.rm = TRUE), warnings = sum(nchar(z$warning) > 0),
             errors = sum(nchar(z$error) > 0), median_seconds = median(z$elapsed),
             max_seconds = max(z$elapsed))
}))
write.csv(fit_status, file.path(run_dir, "fit_status.csv"), row.names = FALSE)
# Native implementation sensitivity may fail; incomplete groups are omitted
# from performance summaries, with all failures retained in fit_status.csv.
primary <- c("pearson", "susie", "control_cov", "oracle_cov", "diagonal_cov", "control_var")
bad_primary <- subset(fit_status, method %in% primary & invalid > 0)
if (nrow(bad_primary)) stop("Unresolved primary-method fits; inspect fit_status.csv before interpretation.")
budgets <- c(0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1)
threshold <- function(values, budget) {
  if (budget == 0) return(Inf)
  if (budget == 1) return(-Inf)
  k <- ceiling((length(values) + 1) * (1-budget))
  if (k > length(values)) Inf else sort(values)[k]
}
metrics <- list(); curves <- list(); threshold_rows <- list(); role_rows <- list()
for (h in c(0, 0.5, 0.8)) for (method in methods) {
  z <- results[results$h == h & results$method == method, ]
  if (any(!z$valid)) next
  calibration <- subset(z, kind == "calibration")
  null <- subset(z, kind == "null")
  for (budget in budgets) {
    cutoff <- threshold(calibration$score, budget)
    threshold_rows[[length(threshold_rows)+1]] <- data.frame(h=h, method=method, budget=budget,
       cutoff=cutoff, calibration_calls=mean(calibration$score > cutoff),
       null_call_rate=mean(null$score > cutoff))
    for (amplitude in c(0.25, 0.5, 1)) {
      pos <- z[z$kind == "positive" & z$amplitude == amplitude, ]
      curves[[length(curves)+1]] <- data.frame(h=h, method=method, amplitude=amplitude,
         budget=budget, null_call_rate=mean(null$score > cutoff),
         correct_call_rate=mean(pos$correct & pos$score > cutoff),
         incorrect_call_rate=mean(!pos$correct & pos$score > cutoff))
    }
  }
  cutoff <- threshold(calibration$score, 0.05)
  for (amplitude in c(0.25, 0.5, 1)) {
    pos <- z[z$kind == "positive" & z$amplitude == amplitude, ]
    metrics[[length(metrics)+1]] <- data.frame(h=h, method=method, amplitude=amplitude,
       n_positive=nrow(pos), top1_accuracy=mean(pos$correct), mean_target_rank=mean(pos$rank),
       null_call_rate_05=mean(null$score > cutoff), correct_call_rate_05=mean(pos$correct & pos$score > cutoff),
       incorrect_call_rate_05=mean(!pos$correct & pos$score > cutoff),
       null_any_cs=if(method == "pearson") NA_real_ else mean(null$ncs > 0),
       target_any_cs=if(method == "pearson") NA_real_ else mean(pos$recovery),
       false_cs_per_query=if(method == "pearson") NA_real_ else mean(pos$false_cs),
       mean_fdp=if(method == "pearson") NA_real_ else mean(pos$false_cs / pmax(1, pos$ncs)),
       pooled_false_cs_fraction=if(method == "pearson" || sum(pos$ncs)==0) NA_real_ else sum(pos$false_cs)/sum(pos$ncs),
       mean_cs_size=if(method == "pearson" || sum(pos$ncs)==0) NA_real_ else sum(pos$set_size_sum)/sum(pos$ncs),
       all_score_ties=mean(pos$ties == 30))
    role <- ifelse((pos$target-1) %% 10 == 0, "root",
                   ifelse((pos$target-1) %% 10 <= 3, "intermediate", "leaf"))
    for (name in c("root", "intermediate", "leaf")) {
      p <- pos[role == name, ]
      role_rows[[length(role_rows)+1]] <- data.frame(h=h, method=method, amplitude=amplitude,
         role=name, n=nrow(p), top1_accuracy=mean(p$correct),
         correct_call_rate_05=mean(p$correct & p$score > cutoff),
         incorrect_call_rate_05=mean(!p$correct & p$score > cutoff))
    }
  }
}
metrics <- do.call(rbind, metrics); curves <- do.call(rbind, curves)
thresholds <- do.call(rbind, threshold_rows); roles <- do.call(rbind, role_rows)
write.csv(metrics, file.path(run_dir, "metrics.csv"), row.names=FALSE)
write.csv(curves, file.path(run_dir, "recovery_curves.csv"), row.names=FALSE)
write.csv(thresholds, file.path(run_dir, "thresholds.csv"), row.names=FALSE)
write.csv(roles, file.path(run_dir, "role_metrics.csv"), row.names=FALSE)

# Paired bootstrap, resampling noise replicates within each of the 30 targets.
# Intervals condition on this network, controls, and the calibrated thresholds.
set.seed(config$seed + 999)
paired <- list()
for (h in c(0, 0.5, 0.8)) for (amplitude in c(0.25, 0.5, 1)) {
  reference <- results[results$h==h & results$amplitude==amplitude & results$kind=="positive" & results$method=="control_cov", ]
  reference <- reference[order(reference$id), ]
  cutoff <- thresholds$cutoff[thresholds$h==h & thresholds$method=="control_cov" & thresholds$budget==0.05]
  reference_value <- as.numeric(reference$correct & reference$score > cutoff)
  boot_index <- replicate(1000, unlist(lapply(split(seq_len(nrow(reference)), reference$target),
                                            function(ii) sample(ii, length(ii), replace=TRUE))))
  for (other in c("pearson", "susie", "diagonal_cov", "oracle_cov", "control_var")) {
    comparator <- results[results$h==h & results$amplitude==amplitude & results$kind=="positive" & results$method==other, ]
    comparator <- comparator[order(comparator$id), ]
    stopifnot(identical(comparator$id, reference$id))
    other_cutoff <- thresholds$cutoff[thresholds$h==h & thresholds$method==other & thresholds$budget==0.05]
    delta <- reference_value - as.numeric(comparator$correct & comparator$score > other_cutoff)
    boot <- colMeans(matrix(delta[boot_index], nrow=nrow(reference)))
    ci <- quantile(boot, c(0.025, 0.975))
    paired[[length(paired)+1]] <- data.frame(h=h, amplitude=amplitude, method="control_cov",
         comparator=other, difference=mean(delta), lower=ci[1], upper=ci[2])
  }
}
write.csv(do.call(rbind, paired), file.path(run_dir, "paired_differences.csv"), row.names=FALSE)
} else {
  saved <- readRDS(file.path(run_dir,"all_results.rds"))
  results <- saved$results; scores <- saved$scores
  metrics <- read.csv(file.path(run_dir,"metrics.csv"))
  curves <- read.csv(file.path(run_dir,"recovery_curves.csv"))
  thresholds <- read.csv(file.path(run_dir,"thresholds.csv"))
  primary <- c("pearson","susie","control_cov","oracle_cov","diagonal_cov","control_var")
}

colors <- c(pearson="#999999", susie="#CD6352", control_cov="#267B92", oracle_cov="#333333", control_var="#709548",
            diagonal_cov="#A98C36", susie_centered="#D39A7B", susielmm_native="#8B63A5")
render <- function(name, width, height, draw) {
  pdf(file.path(run_dir, "figures", paste0(name, ".pdf")), width=width, height=height, useDingbats=FALSE)
  draw(); dev.off()
  png(file.path(run_dir, "figures", paste0(name, ".png")), width=width, height=height, units="in", res=180, type="cairo")
  draw(); dev.off()
}
render("perturbation_recovery", 12, 9, function() {
  par(mfrow=c(3,3), mar=c(3.5,3.8,2.6,0.8), oma=c(4.5,0,2.7,0), mgp=c(2.2,0.6,0), las=1)
  for (amplitude in c(0.25,0.5,1)) for (h in c(0,0.5,0.8)) {
    plot(NA, xlim=c(0,0.2), ylim=c(0,1), xlab="Held-out null-call rate", ylab="Correct target call rate",
         main=sprintf("Network fraction %.1f  |  Signal RMS %.2f",h,amplitude), cex.main=0.9)
    abline(v=0.05, col="grey85", lty=3)
    for (method in primary) {
      z <- curves[curves$h==h & curves$amplitude==amplitude & curves$method==method, ]
      lines(z$null_call_rate, z$correct_call_rate, col=colors[method], lwd=2,
            lty=if(method %in% c("oracle_cov","diagonal_cov","control_var")) 2 else 1)
      point <- z[z$budget==0.05, ]
      points(point$null_call_rate, point$correct_call_rate, pch=16, col=colors[method], cex=0.65)
    }
  }
  mtext("Target recovery with independently calibrated null thresholds", outer=TRUE, line=1, cex=1.2, font=2)
  par(oma=c(0,0,0,0), fig=c(0,1,0,0.065), new=TRUE, mar=c(0,0,0,0)); plot.new()
  legend("center", legend=method_labels[primary], col=colors[primary], lty=c(1,1,1,2,2,2), lwd=2, ncol=3, bty="n", cex=0.82)
})
render("perturbation_native_sets", 12, 4.5, function() {
  par(mfrow=c(1,3), mar=c(4,4,3,1), oma=c(3,0,1,0), mgp=c(2.4,0.7,0), las=1)
  plot_methods <- c("susie", "control_cov", "oracle_cov", "diagonal_cov")
  for (metric in c("null_any_cs", "target_any_cs", "mean_fdp")) {
    plot(NA,xlim=c(0,0.8),ylim=c(0,1),xlab="Network fraction",ylab=switch(metric,
      null_any_cs="Null query with any credible set",target_any_cs="True target in any credible set",mean_fdp="Mean false-set proportion"),
      main=if(metric=="null_any_cs") "Unperturbed queries" else "Perturbed queries: signal RMS 0.5")
    for(method in plot_methods) {
      z <- metrics[metrics$method==method & metrics$amplitude==0.5, ]
      z <- z[order(z$h), ]
      lines(z$h,z[[metric]],col=colors[method],lwd=2,type="b",pch=16)
    }
  }
  par(oma=c(0,0,0,0),fig=c(0,1,0,0.06),new=TRUE,mar=c(0,0,0,0));plot.new()
  legend("center",legend=method_labels[plot_methods],col=colors[plot_methods],lwd=2,ncol=4,bty="n",cex=0.8)
})

# Illustration: h=.8, signal RMS=.5; first discordant query in target/replicate
# order with a unique covariance-adjusted top target and a calibrated call.
# Report its frequency and mark it selected, never as a representative draw.
z <- subset(results,h==0.8 & amplitude==0.5 & kind=="positive")
ordinary <- z[z$method=="susie", ]; adjusted <- z[z$method=="control_cov", ]
adjusted <- adjusted[match(ordinary$id,adjusted$id), ]
adjusted_cutoff <- thresholds$cutoff[thresholds$h==.8 & thresholds$method=="control_cov" & thresholds$budget==.05]
discordant <- ordinary$id[!ordinary$correct & adjusted$correct & adjusted$ties==1 & adjusted$score>adjusted_cutoff]
selected_id <- if(length(discordant)) discordant[1] else ordinary$id[1]
obj <- readRDS(file.path(run_dir,"input_h0.8.rds"))
selected_row <- match(selected_id,obj$meta$id)
selected_meta <- obj$meta[selected_row, ]; target <- selected_meta$target
beta <- selected_meta$amplitude*sqrt(30)/sqrt(sum(obj$X[,target]^2))
signal <- obj$X[,target]*beta; query <- obj$Y[selected_row, ]; background <- query-signal
null_id <- subset(results,h==0.8 & kind=="null")$id[1]
null_y <- obj$Y[match(null_id,obj$meta$id), ]
image_limit <- max(abs(c(signal,background,query,null_y)))
plot_scores <- function(id, method, title) {
  i <- which(results$id==id & results$method==method)
  values <- scores[i, ]
  plot(1:30,values,type="h",lwd=3,col=colors[method],ylim=c(0,1),xlab="Candidate target",ylab=if(method=="pearson") "Absolute Pearson r" else "PIP",main=title)
  if(id==selected_id) abline(v=target,col="black",lty=3)
  cutoff <- thresholds$cutoff[thresholds$h==.8 & thresholds$method==method & thresholds$budget==.05]
  abline(h=cutoff,col="grey40",lty=2)
}
render("perturbation_selected_example",12,7.5,function() {
  par(mfrow=c(2,4),mar=c(4,3.5,3,1),oma=c(0,0,3,0),mgp=c(2.1,.6,0),las=1)
  for(kind in c("positive","null")) {
    mat <- if(kind=="positive") cbind(signal,background,query) else cbind(rep(0,30),null_y,null_y)
    lim <- image_limit; pal <- colorRampPalette(c("#2166AC","white","#B2182B"))(101)
    image(1:3,1:30,t(mat[30:1,]),col=pal,zlim=c(-lim,lim),axes=FALSE,xlab="",ylab="Gene",main=if(kind=="positive") sprintf("Selected query: G%02d",target) else "First held-out null")
    axis(1,at=1:3,labels=c("Signal","Background","Observed"),cex.axis=.7)
    axis(2,at=c(1,11,21,30),labels=c("G30","G20","G10","G01"))
    mtext(sprintf("Blue: -%.1f   White: 0   Red: +%.1f",lim,lim),side=3,line=.1,cex=.65)
    id <- if(kind=="positive") selected_id else null_id
    for(method in c("pearson","susie","control_cov")) plot_scores(id,method,method_labels[method])
  }
  mtext(sprintf("Selected: covariance calls correct target / ordinary SuSiE ranks wrong (%d of %d queries; h = 0.8, RMS = 0.5)",length(discordant),nrow(ordinary)),outer=TRUE,line=1,font=2,cex=.95)
  mtext("Vertical dotted line: true target. Horizontal dashed line: separately calibrated calling threshold.",outer=TRUE,line=-.2,cex=.8)
})
write.csv(data.frame(selected_id=selected_id,target=target,rep=selected_meta$rep,
                    discordant=length(discordant),total=nrow(ordinary),null_id=null_id),
          file.path(run_dir,"illustration_selection.csv"),row.names=FALSE)
writeLines(c("All expected query/method records present.",
             "Primary fits valid; native sensitivity completeness is recorded separately.",
             sprintf("Selected example: %d / %d discordant queries.",length(discordant),nrow(ordinary))),
           file.path(run_dir,"AGGREGATED"))
print(subset(metrics,h==0.8 & amplitude==0.5))
