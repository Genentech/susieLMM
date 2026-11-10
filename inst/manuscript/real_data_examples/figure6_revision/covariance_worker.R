stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);root<-args[1];mode<-args[2];task<-as.integer(args[3])
suppressPackageStartupMessages({library(susieLMM);library(susieR)})
stopifnot(as.character(packageVersion("susieLMM"))=="0.0.18",
          as.character(packageVersion("susieR"))=="0.16.6")
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/helpers.R")
dat<-readRDS(file.path(root,paste0("covariance_",mode,"_prepared.rds")))
fn<-cached_lmm(dat)
message("Fitting covariance ",mode," ",task)
run<-capture_run(fn(dat$X,dat$Y_centered[,task],dat$Sigma,L=20,standardize=FALSE,
                   max_outer_iter=100,final_max_iter=1000,diagnostics=FALSE,verbose=FALSE))
fit<-summarize_fit(run,TRUE,colnames(dat$X))
out<-file.path(root,paste0("covariance_",mode,"_results"));dir.create(out,showWarnings=FALSE)
saveRDS(list(task=task,response=dat$responses[task],fit=fit,
             truth=if(mode=="validation")dat$truth[[task]] else NULL,
             meta=if(mode=="validation")dat$meta[task,,drop=FALSE] else NULL),
        file.path(out,sprintf("fit_%04d.rds",task)))
cat("CS",length(fit$cs),"final convergence",fit$converged,"outer convergence",fit$outer_converged,"\n")
