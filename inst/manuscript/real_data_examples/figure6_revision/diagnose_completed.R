stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- commandArgs(TRUE)[1]
for(folder in c("validation_results","results")) {
  files<-list.files(file.path(root,folder),pattern="rds$",full.names=TRUE)
  rows<-do.call(rbind,lapply(files,function(path){
    x<-readRDS(path)
    do.call(rbind,lapply(names(x$models),function(m){
      f<-x$models[[m]]
      data.frame(task=x$task,method=m,converged=f$converged,niter=f$niter,
                 outer_converged=if(is.null(f$outer_converged))NA else f$outer_converged,
                 elapsed=f$elapsed)
    }))
  }))
  cat("\n",folder,"completed tasks",length(files),"\n")
  print(do.call(rbind,lapply(split(rows,rows$method),function(d)
    data.frame(method=d$method[1],n=nrow(d),failed=sum(!d$converged),
               outer_failed=sum(d$outer_converged==FALSE,na.rm=TRUE),
               max_iter=max(d$niter),max_seconds=max(d$elapsed)))))
  write.csv(rows,file.path(root,paste0(folder,"_progress_diagnostics.csv")),row.names=FALSE)
}
