script <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
source(file.path(script,"common.R"))
suppressPackageStartupMessages(library(Matrix))
source(file.path(script_dir,"generator4.R"))
baseline <- readRDS(file.path(result_root,"figure4",paste0("rep_sim4_",rep_id,".rds")))
stopifnot(all(baseline$susieR_version=="0.16.6"))
p <- 1000L; k <- 10L; rho <- 0.1
block_props <- c(0.4,0.3,0.1,0.1,0.05,rep(0.01,5))
rows <- list()
set.seed(rep_id)
for(n in c(100L,500L,1000L,5000L,10000L)) {
  block_sizes <- as.integer(n*block_props)
  stopifnot(sum(block_sizes)==n)
  # Keep the original generator and RNG draw order, including full Cholesky.
  Sigma <- get_Sigma_weak(block_sizes,rho)
  chol_factor <- t(chol(Sigma))
  X_indep <- matrix(rnorm(n*p),n,p)
  X <- scale(as.matrix(chol_factor %*% X_indep))
  causal <- sample(seq_len(p),k)
  beta <- numeric(p); beta[causal] <- rnorm(k)
  signal <- as.vector(X %*% beta)
  g <- as.vector(chol_factor %*% rnorm(n))
  epsilon <- rnorm(n)
  rng_after_simulation <- .Random.seed
  rm(Sigma,chol_factor,X_indep)
  gc(verbose=FALSE)
  # Exact exchangeable covariance for newly generated, independent controls.
  set.seed(4000000L+100000L*rep_id+n)
  group <- rep(seq_along(block_sizes),block_sizes)
  shared <- matrix(rnorm(10L*1000L),10L,1000L)
  controls <- sqrt(rho)*shared[group,,drop=FALSE] +
    sqrt(1-rho)*matrix(rnorm(n*1000L),n,1000L)
  U <- pc_basis(t(controls))
  rm(controls,shared)
  for(sg in sigma_grid) {
    y <- signal+sqrt(sg)*g+epsilon
    replay <- susieR::susie(X,y,L=20,standardize=FALSE,max_iter=5000,verbose=FALSE)
    stopifnot(isTRUE(replay$converged))
    old <- baseline[baseline$n==n & baseline$sigma_g2==sg,]
    stopifnot(nrow(old)==1L)
    m <- cs_metrics(replay,causal)
    close(m$power,old$pow_std,1e-12); close(m$fdr,old$fdr_std,1e-12)
    rows[[length(rows)+1L]] <- cbind(data.frame(seed=rep_id,n=n,sigma_g2=sg),
      fit_pc(X,y,U,causal,5000L))
    message("Figure4 seed=",rep_id," n=",n," sg=",sg," complete")
  }
  .Random.seed <- rng_after_simulation
  rm(X,U,replay,signal,g,epsilon)
  gc(verbose=FALSE)
}
save_result(rows,4)
