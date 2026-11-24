# Shared settings; generator.R is copied verbatim from Figure 2 worker.R's
# make_base_block through credible_set_metrics (verified in pilot audit).
suppressPackageStartupMessages({
  library(Matrix)
  library(susieR)
  library(susieLMM)
})
script_file <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
code_dir <- dirname(script_file)
repo_root <- Sys.getenv("SUSIELMM_REPO_DIR", "/cv/home/chub9/R/dev/susielmm")
run_dir <- Sys.getenv("MISSPEC_RUN_DIR", "/cv/scratch/u/chub9/susielmm/covariance_misspecification_20261019")
source(file.path(code_dir, "generator.R"))
n <- p <- 1000L
n_causal <- 10L
n_blocks <- 100L
block_size <- 10L
rho <- 0.7
sigma_e2 <- 1
beta_mode <- "normal"
beta_sd <- 1
er_min_eigenvalue <- 0.01
architectures <- c("Identity", "Block", "ER", "AR1")
sigma_grid <- c(0.1, 1, 4, 10)
kappa_grid <- c(0, 0.25, 0.5, 0.75, 1)
task_grid <- expand.grid(rep = 1:100, arch = architectures, stringsAsFactors = FALSE)
stopifnot(as.character(packageVersion("susieLMM")) == "0.0.18",
          as.character(packageVersion("susieR")) == "0.16.6")

make_permutation <- function(rep) {
  old_rng <- .Random.seed
  on.exit(assign(".Random.seed", old_rng, envir = .GlobalEnv))
  set.seed(100000L + rep)
  sample.int(n)
}

outer_converged <- function(fit) {
  if (identical(fit$fit_mode, "susie_identity_fallback")) return(TRUE)
  h <- fit$history
  if (nrow(h) < 2L) return(NA)
  old <- as.numeric(h[nrow(h) - 1L, c("sigma2", "sigma_g2")])
  new <- as.numeric(h[nrow(h), c("sigma2", "sigma_g2")])
  all(abs(new - old) / pmax(old, 1e-8) < 1e-4)
}
