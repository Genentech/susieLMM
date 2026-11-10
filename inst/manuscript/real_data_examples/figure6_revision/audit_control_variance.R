stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root<-commandArgs(TRUE)[1]
x<-readRDS(file.path(root,"controls.rds"))$cells
v<-apply(x,1,var)
print(quantile(v,c(0,.01,.1,.25,.5,.75,.9,.99,1)))
cat("Variance CV",sd(v)/mean(v),"fraction outside [0.5,2]",mean(v<.5|v>2),"\n")
saveRDS(v,file.path(root,"control_gene_variance.rds"))
