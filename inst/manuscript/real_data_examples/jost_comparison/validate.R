#!/usr/bin/env Rscript
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
suppressPackageStartupMessages({library(susieLMM); library(RNAFingerprinting)})
message("Versions: susieR ",packageVersion("susieR"),"; susieLMM ",packageVersion("susieLMM"))
ns <- asNamespace("RNAFingerprinting")
source_env <- new.env(parent=ns)
sys.source("/cv/scratch/u/chub9/susielmm/chemical_pc_comparison/rna-fingerprinting/R/classify.R",source_env)
stopifnot(identical(body(source_env$classify),body(get("classify",ns))))
asset <- readRDS(file.path(root,"assets","rnaf_1.rds"))
model <- readRDS(file.path(root,"assets","model_1.rds"))
Sigma <- readRDS(file.path(root,"assets","Sigma_1.rds"))
U <- readRDS(file.path(root,"assets","U_1.rds"))
X <- readRDS(file.path(root,"assets","X.rds"))
chosen <- c(which(asset$query_meta$evaluation_role=="test_ntc")[1],which(asset$query_meta$evaluation_role=="positive")[1])
parity <- list()
for(j in chosen) {
  y <- asset$data[,asset$query_meta$cell_name[j]]
  set.seed(20260912L)
  optimized <- fit_rotated(model$X_tilde,model$X_tilde^2,model$lambda,as.vector(crossprod(U,y-mean(y))),var(y))
  set.seed(20260912L)
  stock <- susieLMM::susieLMM(X,y,Sigma,L=20,diagnostics=FALSE,verbose=FALSE)
  pip_error <- max(abs(optimized$model$pip-stock$model$pip))
  s <- sets_from_susie(stock$model,colnames(X)); o <- sets_from_susie(optimized$model,colnames(X))
  stopifnot(pip_error<1e-7,identical(s$sets,o$sets),
            max(abs(c(0,s$lbf-o$lbf)))<1e-6)
  parity[[length(parity)+1]] <- data.frame(role=asset$query_meta$evaluation_role[j],max_pip_error=pip_error,
                                          variance_error=max(abs(c(stock$sigma2-optimized$sigma2,stock$sigma_g2-optimized$sigma_g2))))
}
rm(Sigma,U,X,model,optimized,stock);gc()

# Compare the released classifier with an instrumented sequential map, using
# identical random streams. This checks that checkpoint instrumentation does
# not change any posterior, filtering, joint-fingerprint, or output logic.
fingerprints <- readRDS(file.path(root,"assets","fingerprints.rds"))
keep <- c(asset$train_cells,asset$query_meta$cell_name[chosen])
data <- asset$data[,keep,drop=FALSE]
labels <- asset$condition_meta[keep]
stock_classifier <- get("classify",ns)
set.seed(1448145)
stock_result <- stock_classifier(data,labels,fingerprints,group_level=FALSE,top=100,mc.cores=1)
e <- new.env(parent=ns)
captured <- list()
e$pbmclapply <- function(X,FUN,mc.cores=1,...) lapply(X,function(j) {
  ans <- FUN(j)
  captured[[j]] <<- ans
  ans
})
instrumented <- stock_classifier; environment(instrumented) <- e
set.seed(1448145)
instrumented_result <- instrumented(data,labels,fingerprints,group_level=FALSE,top=100,mc.cores=1)
stopifnot(isTRUE(all.equal(stock_result,instrumented_result,tolerance=1e-12)))
for(j in seq_along(captured)) {
  parsed <- sets_from_rnaf(captured[[j]])
  if(length(parsed$sets)) {
    stopifnot(identical(paste(vapply(parsed$sets,paste,character(1),collapse=","),collapse=";"),unname(stock_result$full_assignment[j])))
  } else stopifnot(stock_result$full_assignment[j]=="unassigned")
}
write.csv(do.call(rbind,parity),file.path(root,"numerical_validation.csv"),row.names=FALSE)
atomic_save(list(stock_classifier_matches=TRUE,optimized_model_matches=TRUE,session=sessionInfo()),file.path(root,"validation.rds"))
message("Both numerical parity checks passed")
