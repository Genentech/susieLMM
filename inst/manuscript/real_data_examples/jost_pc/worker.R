source(file.path(Sys.getenv("JOST_PC_ROOT"),"code/common.R"))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
chunk <- readRDS(file.path(assets,sprintf("chunk_%04d.rds",task)))
stopifnot(identical(task,chunk$task))
X <- readRDS(file.path(base,"assets/selected_X.rds"))
model <- readRDS(file.path(assets,sprintf("model_%02d.rds",chunk$model_id)))
stopifnot(identical(rownames(X),rownames(chunk$Y_pc)),
  !any(chunk$meta$cell_name %in% model$training_cells))
rows <- vector("list",nrow(chunk$meta))
for(j in seq_len(nrow(chunk$meta))) {
  cell <- chunk$meta[j,]
  path <- file.path(results,sprintf("cell_%05d.rds",cell$cell_index))
  if(file.exists(path)) {
    previous <- readRDS(path)
    stopifnot(identical(previous$summary$cell_name,cell$cell_name),
              previous$summary$task==task)
    rows[[j]] <- previous$summary
    next
  }
  message("Task ",task,": fitting cell ",j,"/",nrow(chunk$meta))
  run <- capture_fit(X,chunk$Y_pc[,j],100L)
  initial_converged <- isTRUE(run$fit$converged)
  warnings <- run$warnings; seconds <- run$seconds
  if(!initial_converged) {
    run <- capture_fit(X,chunk$Y_pc[,j],1000L)
    warnings <- unique(c(warnings,run$warnings));seconds <- seconds+run$seconds
  }
  fit <- run$fit; pip <- fit$pip
  stopifnot(length(pip)==4098L,all(is.finite(pip)),all(pip>=0 & pip<=1))
  target <- match(cell$true_gene,colnames(X))
  rank <- if(is.na(target)) NA_integer_ else match(target,order(pip,decreasing=TRUE))
  cs <- fit$sets$cs
  hits <- if(is.na(target)) FALSE else any(vapply(cs,function(s) target %in% s,TRUE))
  rows[[j]] <- data.frame(cell_index=cell$cell_index,cell_name=cell$cell_name,
    true_gene=cell$true_gene,role=cell$role,model_id=chunk$model_id,task=task,
    max_pip=max(pip),rank=rank,n_cs=length(cs),target_recovered=hits,
    converged=isTRUE(fit$converged),initial_converged=initial_converged,
    n_iter=fit$niter,elapsed_seconds=seconds,n_warnings=length(warnings),
    projection_fraction=chunk$projection_fraction[j])
  save_new(list(summary=rows[[j]],pip=pip,sets=cs,warnings=warnings,
    susieR_version=as.character(packageVersion("susieR"))),path)
  rm(run,fit);gc()
}
out <- file.path(results,sprintf("chunk_%04d.rds",task))
if(!file.exists(out)) save_new(do.call(rbind,rows),out)
message("Completed chunk ",task)
