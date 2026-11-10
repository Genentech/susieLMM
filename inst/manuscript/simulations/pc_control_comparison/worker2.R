script <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
source(file.path(script,"common.R"))
source(file.path(script_dir,"generator2.R"))
baseline <- readRDS(file.path(result_root,"figure2",sprintf("rep_%03d.rds",rep_id)))
stopifnot(all(baseline$susie_version=="0.16.6"))
rows <- list()
for(arch in c("Identity","Block","ER","AR1")) {
  sim <- simulate_architecture(arch,rep_id)
  signal <- as.vector(sim$X %*% sim$beta)
  # Independent controls drawn after the original simulated data, with their
  # own seed. Blockwise Cholesky avoids changing the original query generator.
  set.seed(2000000L+100L*rep_id+match(arch,c("Identity","Block","ER","AR1")))
  white <- matrix(rnorm(n*1000L),n,1000L)
  blocks <- lapply(1:100,function(b) {
    ix <- ((b-1L)*10L+1L):(b*10L); sim$Sigma[ix,ix,drop=FALSE]
  })
  U <- pc_basis(t(transform_independent_rows(white,blocks)))
  for(sg in sigma_grid) {
    y <- signal+sqrt(sg)*sim$g_unit+sim$epsilon_unit
    old <- baseline[baseline$arch==arch & baseline$sigma_g2==sg & baseline$method=="SuSiE",]
    stopifnot(nrow(old)==1L)
    close(sum(sim$beta^2),old$beta_sum_squares)
    replay <- susieR::susie(sim$X,y,L=20,standardize=FALSE,max_iter=1000,verbose=FALSE)
    stopifnot(isTRUE(replay$converged))
    metrics <- cs_metrics(replay,sim$causal)
    for(field in c("power","fdr","total_cs","false_cs")) close(metrics[[field]],old[[field]])
    close(replay$sigma2,old$sigma2_est,1e-6)
    rows[[length(rows)+1L]] <- cbind(data.frame(seed=rep_id,arch=arch,sigma_g2=sg),
      fit_pc(sim$X,y,U,sim$causal,1000L))
    message("Figure2 seed=",rep_id," arch=",arch," sg=",sg," complete")
  }
}
save_result(rows,2)
