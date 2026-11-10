source(file.path(Sys.getenv("JOST_COVARIANCE_ROOT"), "code/common.R"))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
chunk <- readRDS(file.path(assets,sprintf("chunk_%04d.rds",task)))
stopifnot(identical(task,chunk$task))
asset <- readRDS(file.path(assets,sprintf("model_%02d.rds",chunk$model_id)))
stopifnot(asset$model_id==chunk$model_id, !any(chunk$meta$cell_name %in% asset$training_cells))
Xsq <- asset$X_tilde^2
summary <- vector("list",nrow(chunk$meta))
for(j in seq_len(nrow(chunk$meta))) {
  cell <- chunk$meta[j,]
  path <- file.path(results,sprintf("cell_%05d.rds",cell$cell_index))
  if(file.exists(path)) {
    previous <- readRDS(path)
    stopifnot(identical(previous$summary$cell_name,cell$cell_name),previous$summary$task==task)
    summary[[j]] <- previous$summary
    next
  }
  message("Task ",task,": fitting cell ",j,"/",nrow(chunk$meta))
  fitted <- capture_fit(function() fit_rotated(asset$X_tilde,Xsq,asset$lambda,
                                chunk$Y_tilde[,j],chunk$y_variance[j]))
  fit <- fitted$value; pip <- fit$model$pip
  stopifnot(length(pip)==4098L,all(is.finite(pip)),all(pip>=0 & pip<=1))
  target <- match(cell$true_gene,asset$perturbation_names)
  rank <- if(is.na(target)) NA_integer_ else match(target,order(pip,decreasing=TRUE))
  cs <- fit$model$sets$cs
  hits <- if(is.na(target)) FALSE else any(vapply(cs,function(s) target %in% s,TRUE))
  summary[[j]] <- data.frame(cell_index=cell$cell_index,cell_name=cell$cell_name,
    true_gene=cell$true_gene,role=cell$role,model_id=chunk$model_id,task=task,
    max_pip=max(pip),rank=rank,n_cs=length(cs),target_recovered=hits,
    sigma2=fit$sigma2,sigma_g2=fit$sigma_g2,outer_iterations=fit$outer_iterations,
    outer_converged=fit$outer_converged,susie_converged=isTRUE(fit$model$converged),
    elapsed_seconds=fitted$seconds,n_warnings=length(fitted$warnings))
  save_new(list(summary=summary[[j]],pip=pip,sets=cs,warnings=fitted$warnings,
                susieR_version=as.character(packageVersion("susieR")),
                susieLMM_version=as.character(packageVersion("susieLMM"))),path)
  rm(fitted,fit); gc()
}
out <- file.path(results,sprintf("chunk_%04d.rds",task))
if(!file.exists(out)) save_new(do.call(rbind,summary),out)
message("Completed chunk ",task)
