args <- commandArgs(TRUE)
workflow <- normalizePath(args[1]); out <- normalizePath(args[2])
third <- if(length(args)>2) args[3] else "susielmm_native"
stopifnot(third %in% c("susielmm_native","control_cov"))
fine <- readRDS(file.path(workflow,"runs/fine_grid_20261022_v1/all_results.rds"))$results
if(third=="susielmm_native") {
  native <- readRDS(file.path(workflow,"runs/native_grid_20261022_v1/all_results.rds"))$results
  fine <- rbind(fine[fine$method %in% c("pearson","susie"),],native)
}
methods <- c("susie","pearson",third)
cutoff <- function(x,q) {
  if(q==0) return(Inf)
  if(q==1) return(-Inf)
  sort(x)[ceiling((length(x)+1)*(1-q))]
}
summarize <- function(z,amplitude,q) {
  cal <- z[z$kind=="calibration",]; nul <- z[z$kind=="null",]
  pos <- z[z$kind=="positive" & z$amplitude==amplitude,]
  stopifnot(nrow(cal)==1000,nrow(nul)==1000,nrow(pos)==6000)
  lo <- cutoff(ifelse(cal$valid,cal$score,0),q)
  hi <- cutoff(ifelse(cal$valid,cal$score,1),q)
  tmin <- sum(ifelse(pos$valid,pos$correct & pos$score>hi,FALSE))
  tmax <- sum(ifelse(pos$valid,pos$correct & pos$score>lo,TRUE))
  fmin <- sum(ifelse(pos$valid,!pos$correct & pos$score>hi,FALSE)) +
          sum(ifelse(nul$valid,nul$score>hi,FALSE))
  fmax <- sum(ifelse(pos$valid,!pos$correct & pos$score>lo,TRUE)) +
          sum(ifelse(nul$valid,nul$score>lo,TRUE))
  cs <- z$method[1]!="pearson"
  data.frame(h=z$h[1],method=z$method[1],amplitude=amplitude,budget=q,
    fdr_lower=fmin/max(1,fmin+tmax),fdr_upper=fmax/max(1,fmax+tmin),
    true_calls_lower=tmin,true_calls_upper=tmax,false_calls_lower=fmin,false_calls_upper=fmax,
    correct_lower=tmin/nrow(pos),correct_upper=tmax/nrow(pos),
    null_lower=mean(ifelse(nul$valid,nul$score>hi,FALSE)),
    null_upper=mean(ifelse(nul$valid,nul$score>lo,TRUE)),
    null_cs_lower=if(cs) mean(ifelse(nul$valid,nul$ncs>0,FALSE)) else NA_real_,
    null_cs_upper=if(cs) mean(ifelse(nul$valid,nul$ncs>0,TRUE)) else NA_real_,
    invalid_cal=sum(!cal$valid),invalid_null=sum(!nul$valid),invalid_positive=sum(!pos$valid))
}
rows <- list()
for(h in (0:9)/10) for(method in methods) {
  z <- fine[fine$h==h & fine$method==method,]
  rows[[length(rows)+1]] <- summarize(z,.5,.05)
}
main <- do.call(rbind,rows)
write.csv(main,file.path(out,"main_metrics.csv"),row.names=FALSE)
original <- readRDS(file.path(workflow,"runs/evaluation_20261022_v1/all_results.rds"))$results
rows <- list()
for(h in c(0,.5,.8)) for(method in methods) for(amplitude in c(.25,.5,1))
  for(q in c(0,.005,.01,.02,.05,.1,.2,.4,.6,.8,1)) {
    z <- original[original$h==h & original$method==method,]
    rows[[length(rows)+1]] <- summarize(z,amplitude,q)
  }
curves <- do.call(rbind,rows)
write.csv(curves,file.path(out,"recovery_curves.csv"),row.names=FALSE)
stopifnot(all(main$fdr_lower<=main$fdr_upper),all(curves$correct_lower<=curves$correct_upper))
writeLines(third,file.path(out,"third_method.txt"))
writeLines("Rates recomputed from full-precision fits; unresolved outcomes bounded, never dropped.",file.path(out,"DATA_READY"))
print(main[main$h %in% c(0,.5,.8,.9),])
