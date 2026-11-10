args <- commandArgs(TRUE)
run_dir <- normalizePath(args[1])
source(file.path(run_dir, "code", "perturb_common.R"))
metrics <- read.csv(file.path(run_dir, "metrics.csv"))
config <- readRDS(file.path(run_dir, "config.rds"))
results <- read.csv(file.path(run_dir, "query_results.csv"))
cutoff <- function(values) sort(values)[ceiling((length(values)+1)*.95)]
# For incomplete native fits, bound rates over all queries rather than select
# converged queries. Unknown calibration scores can lie anywhere in [0,1].
bound_rows <- list()
for(h in c(0,.5,.8)) for(method in methods) {
  z <- results[results$h==h & results$method==method, ]
  cal <- z[z$kind=="calibration", ]; null <- z[z$kind=="null", ]
  lo_cut <- cutoff(ifelse(cal$valid,cal$score,0))
  hi_cut <- cutoff(ifelse(cal$valid,cal$score,1))
  for(amplitude in c(.25,.5,1)) {
    pos <- z[z$kind=="positive" & z$amplitude==amplitude, ]
    known_correct <- ifelse(pos$valid,pos$correct,FALSE)
    positive_low <- ifelse(pos$valid,known_correct & pos$score>hi_cut,FALSE)
    positive_high <- ifelse(pos$valid,known_correct & pos$score>lo_cut,TRUE)
    null_low <- ifelse(null$valid,null$score>hi_cut,FALSE)
    null_high <- ifelse(null$valid,null$score>lo_cut,TRUE)
    null_cs_low <- ifelse(null$valid,null$ncs>0,FALSE)
    null_cs_high <- ifelse(null$valid,null$ncs>0,TRUE)
    bound_rows[[length(bound_rows)+1]] <- data.frame(h=h,method=method,amplitude=amplitude,
      calibration_invalid=sum(!cal$valid),null_invalid=sum(!null$valid),positive_invalid=sum(!pos$valid),
      cutoff_lower=lo_cut,cutoff_upper=hi_cut,
      top1_accuracy_lower=mean(known_correct),top1_accuracy_upper=mean(known_correct | !pos$valid),
      correct_call_rate_05_lower=mean(positive_low),correct_call_rate_05_upper=mean(positive_high),
      null_call_rate_05_lower=mean(null_low),null_call_rate_05_upper=mean(null_high),
      null_any_cs_lower=if(method=="pearson") NA_real_ else mean(null_cs_low),
      null_any_cs_upper=if(method=="pearson") NA_real_ else mean(null_cs_high))
  }
}
bounds <- do.call(rbind,bound_rows)
write.csv(bounds,file.path(run_dir,"performance_bounds.csv"),row.names=FALSE)
colors <- c(pearson="#888888",susie="#CD6352",control_cov="#267B92",susielmm_native="#8B63A5",
            susie_centered="#D39A7B",control_var="#709548")
render <- function(name,width,height,draw) {
  pdf(file.path(run_dir,"figures",paste0(name,".pdf")),width=width,height=height,useDingbats=FALSE)
  draw();dev.off()
  png(file.path(run_dir,"figures",paste0(name,".png")),width=width,height=height,units="in",res=200,type="cairo")
  draw();dev.off()
}
render("perturbation_overview",12,4.5,function() {
  par(mfrow=c(1,3),mar=c(4.2,4.5,3,1),oma=c(2.5,0,2,0),mgp=c(2.7,.7,0),las=1)
  core <- c("pearson","susie","control_cov")
  for(metric in c("top1_accuracy","correct_call_rate_05","null_any_cs")) {
    plot(NA,xlim=c(0,.8),ylim=c(0,100),xlab="Network fraction of residual variance",ylab="Percent",
         main=switch(metric,top1_accuracy="A   Top-ranked target is correct",
                     correct_call_rate_05="B   Correct call at calibrated threshold",null_any_cs="C   Null query returns a credible set"),cex.main=.9)
    for(method in core) {
      if(metric=="null_any_cs" && method=="pearson") next
      z <- metrics[metrics$method==method & metrics$amplitude==.5, ]
      z <- z[order(z$h), ]
      lines(z$h,100*z[[metric]],col=colors[method],lwd=2.5,type="b",pch=16)
    }
    if(metric=="correct_call_rate_05") mtext("5% calibration target; actual null rates in metrics.csv",side=3,line=.2,cex=.65)
    if(metric=="null_any_cs") mtext("Native 95% sets; not a 5% error-rate guarantee",side=3,line=.2,cex=.65)
  }
  mtext("Single-gene perturbations: signal RMS 0.5, average noise variance 1",outer=TRUE,line=.7,font=2,cex=1.15)
  par(oma=c(0,0,0,0),fig=c(0,1,0,.07),new=TRUE,mar=c(0,0,0,0));plot.new()
  legend("center",legend=method_labels[core],col=colors[core],lwd=2.5,ncol=3,bty="n")
})
render("perturbation_native_sensitivity",12,4.5,function() {
  par(mfrow=c(1,3),mar=c(4,4,3,1),oma=c(2.8,0,2,0),mgp=c(2.5,.7,0),las=1)
  compare <- c("susie_centered","susielmm_native","control_cov")
  for(metric in c("top1_accuracy","correct_call_rate_05","null_any_cs")) {
    plot(NA,xlim=c(0,.8),ylim=c(0,100),xlab="Network fraction",ylab="Percent",
         main=switch(metric,top1_accuracy="Top-ranked target is correct",correct_call_rate_05="Correct call: 5% calibration target",null_any_cs="Null query with any credible set"),cex.main=.9)
    for(method in compare) {
      z <- bounds[bounds$method==method & bounds$amplitude==.5, ]
      z <- z[order(z$h), ]
      lower <- z[[paste0(metric,"_lower")]]; upper <- z[[paste0(metric,"_upper")]]
      lines(z$h,100*lower,col=colors[method],lwd=2,type="b",pch=16,lty=if(method=="control_cov") 2 else 1)
      segments(z$h,100*lower,z$h,100*upper,col=colors[method],lwd=2)
    }
  }
  mtext("Native sensitivity: lines show lower bounds; bars bound unresolved fits (not confidence intervals)",outer=TRUE,line=.6,cex=.95,font=2)
  par(oma=c(0,0,0,0),fig=c(0,1,0,.08),new=TRUE,mar=c(0,0,0,0));plot.new()
  legend("center",legend=method_labels[compare],col=colors[compare],lty=c(1,1,2),lwd=2,ncol=3,bty="n",cex=.9)
})

# Actual score variance under the null versus an isotropic approximation.
# These are linear centered scores, not variances of the normalized correlation.
xc <- scale(config$X,center=TRUE,scale=FALSE)
rows <- list()
for(h in c(0,.5,.8)) {
  covariance <- h*config$Sigma+(1-h)*diag(30)
  ratio <- colSums(xc*(covariance %*% xc))/colSums(xc^2)/mean(diag(covariance))
  rows[[as.character(h)]] <- data.frame(h=h,target=1:30,gene=colnames(config$X),score_variance_ratio=ratio)
}
write.csv(do.call(rbind,rows),file.path(run_dir,"linear_score_variance.csv"),row.names=FALSE)
writeLines("Overview and native sensitivity figures rendered.",file.path(run_dir,"REVIEWED"))
