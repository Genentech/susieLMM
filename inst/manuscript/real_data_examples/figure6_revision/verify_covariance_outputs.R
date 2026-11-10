stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root<-commandArgs(TRUE)[1]
base<-read.csv(file.path(root,"summary/mappings.csv"),check.names=FALSE)
for(mode in "real") {
  ids<-if(mode=="real")seq_len(752) else unlist(lapply(0:49,function(i)6*i+1:3))
  final_failures<-outer_failures<-0L
  for(i in ids) {
    path<-file.path(root,paste0("covariance_",mode,"_results"),sprintf("fit_%04d.rds",i))
    stopifnot(file.exists(path))
    x<-readRDS(path);f<-x$fit
    stopifnot(x$task==i,length(f$pip)==4098,length(f$beta)==4098,
              all(is.finite(f$pip)),all(f$pip>=0 & f$pip<=1),all(is.finite(f$beta)),
              is.finite(f$sigma2),f$sigma2>0,is.finite(f$sigma_g2),f$sigma_g2>=0,
              length(f$cs)==length(f$cs_lbf),all(is.finite(f$cs_lbf)),
              nrow(f$history)>0,all(unlist(f$cs)%in%names(f$pip)))
    if(mode=="real")stopifnot(x$response==base$response_name[i]) else
      stopifnot(x$meta$task==i,x$meta$snr%in%c(0,.01,.05))
    final_failures<-final_failures+!f$converged
    outer_failures<-outer_failures+!isTRUE(f$outer_converged)
  }
  cat(mode,length(ids),"complete valid saved fits; final/outer nonconvergence:",final_failures,outer_failures,"\n")
}
writeLines("All 752 covariance fits validated",file.path(root,"covariance_outputs_verified.txt"))
