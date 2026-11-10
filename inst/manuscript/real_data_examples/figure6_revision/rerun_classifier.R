stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root<-commandArgs(TRUE)[1]
suppressPackageStartupMessages({library(RNAFingerprinting);library(RNAFingerprintingData)})
source("/cv/home/chub9/R/dev/susielmm/inst/manuscript/real_data_examples/figure6_revision/seeded_classifier.R")
dat<-readRDS(file.path(root,"validation_prepared.rds"))
ctrl<-readRDS(file.path(root,"controls.rds"))
train<-ctrl$cells[,dat$provenance$training_indices,drop=FALSE]
dictionary<-RNAFingerprintingData::LoadPrecomputedDictionary(name="gwps",gene_key="SYMBOL")
fp<-dictionary$fingerprints
fp$Lambdas<-fp$Lambdas[rownames(dat$X),colnames(dat$X),drop=FALSE]
fp$dists<-lapply(fp$dists[colnames(dat$X)],function(z)z[rownames(dat$X),,drop=FALSE])
stopifnot(max(abs(fp$Lambdas-dat$X))<1e-10)
combined<-cbind(train,dat$Y_raw)
labels<-c(rep("control",ncol(train)),colnames(dat$Y_raw));names(labels)<-colnames(combined)
set.seed(1448145)
result<-seeded_classifier()(combined,labels,fp,group_level=TRUE,top=100,
                           mc.cores=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
old<-file.path(root,"validation_rnaf.rds")
archive<-file.path(root,"validation_rnaf_initial_parallel_rng.rds")
stopifnot(!file.exists(archive),file.copy(old,archive))
saveRDS(list(result=result,responses=dat$responses,truth=dat$truth,meta=dat$meta,
             monte_carlo_seed_rule="1448145 + query index"),old)
message("Deterministic classifier complete")
