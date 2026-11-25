# Historical two-group simulation, preserved as a descriptive benchmark.
# Run after installing the package: Rscript .github/scripts/benchmark-two-group.R
# A single simulated realization is not a cross-platform correctness contract.
library(susieLMM)

  
  set.seed(42)
  n <- 1000
  p <- 1000
  k <- 10 
  
  # 1. Simplified Sigma
  group_ind <- c(rep(0, n/2), rep(1, n/2))
  Sigma <- outer(group_ind, group_ind, "==") * 0.9
  diag(Sigma) <- 1 
  
  # 2. Generate Confounded X and y
  X <- matrix(rnorm(n * p), n, p) + (group_ind * 0.5) 
  X <- scale(X)
  
  sigma_g_true <- 40
  sigma_e_true <- 1
  
  z <- MASS::mvrnorm(n=1, mu=rep(0, n), Sigma = sigma_g_true * Sigma)
  
  causal_indices <- sample(1:p, k)
  beta <- rep(0, p)
  beta[causal_indices] <- rnorm(k, 0, 1)
  
  y <- as.numeric(X %*% beta + z + rnorm(n, sd = sqrt(sigma_e_true)))
  is_causal <- beta != 0
  
  # 3. Run susieLMM
  res_lmm <- susieLMM(X, y, Sigma, L=20)
  pip_lmm <- res_lmm$model$pip
  
  fp_lmm <- sum(pip_lmm > 0.9 & !is_causal)
  fn_lmm <- sum(pip_lmm < 0.9 & is_causal)
  
  # 4. Run Standard SuSiE
  res_standard <- susieR::susie(X, y, L=20)
  pip_std <- res_standard$pip
  
  fp_std <- sum(pip_std > 0.9 & !is_causal)
  fn_std <- sum(pip_std < 0.9 & is_causal)
  
  print(data.frame(
    method = c("susieLMM", "SuSiE"),
    false_positives = c(fp_lmm, fp_std),
    false_negatives = c(fn_lmm, fn_std)
  ))
  sessionInfo()
