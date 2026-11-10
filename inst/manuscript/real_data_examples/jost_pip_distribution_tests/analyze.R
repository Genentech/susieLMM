#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
script_dir <- Sys.getenv("JOST_PIP_TEST_SCRIPT_DIR", dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))))
repo <- normalizePath(file.path(script_dir, "../../../.."))
source_root <- "/cv/scratch/u/chub9/susielmm/jost_crossfit"
scratch <- "/cv/scratch/u/chub9/susielmm/jost_pip_distribution_tests"
out <- file.path(script_dir, "summary")
dir.create(scratch, recursive=TRUE, showWarnings=FALSE)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
message("Loading the completed paired fivefold fits")
dat <- readRDS(file.path(source_root, "exploration_output/exploration_combined.rds"))
S <- dat$pip_susie
M <- dat$pip_susieLMM
stopifnot(identical(dim(S), c(2110L,4098L)), identical(dim(S),dim(M)),
          identical(rownames(S),rownames(M)), identical(colnames(S),colnames(M)),
          !anyDuplicated(rownames(S)), all(is.finite(S)), all(is.finite(M)),
          all(S>=0 & S<=1), all(M>=0 & M<=1))
manifest <- readRDS(file.path(source_root, "assets/ntc_fold_manifest.rds"))
manifest <- manifest[match(rownames(S), manifest$cell_name), ]
stopifnot(identical(manifest$cell_name,rownames(S)), all(table(manifest$fold)==422))
stopifnot(all(dat$metrics$susie_converged),
          all(dat$metrics$outer_converged[dat$metrics$method=="susieLMM"]))
metric_S <- cbind(maximum=apply(S,1,max), total=rowSums(S))
metric_M <- cbind(maximum=apply(M,1,max), total=rowSums(M))

# Fixed before inspecting the new tests. No fingerprint is treated as an
# independent replicate. Tiny numerical differences are rounded only in tests.
scopes <- c(list(pooled=seq_len(nrow(S))), setNames(lapply(1:5,function(k) which(manifest$fold==k)),paste0("fold_",1:5)))
wilcox_rows <- list()
for (scope in names(scopes)) for (metric in colnames(metric_S)) {
  idx <- scopes[[scope]]
  s <- metric_S[idx,metric]; m <- metric_M[idx,metric]
  d <- round(m-s, if(metric=="maximum") 12 else 10)
  fit <- wilcox.test(d, alternative="two.sided", exact=FALSE, correct=TRUE, digits.rank=7)
  nz <- d[d!=0]
  ranks <- rank(signif(abs(nz),7),ties.method="average")
  sign_p <- if(length(nz)) binom.test(sum(nz>0),length(nz),p=.5)$p.value else 1
  wilcox_rows[[length(wilcox_rows)+1L]] <- data.frame(scope=scope,metric=metric,n=length(idx),
    susie_mean=mean(s),lmm_mean=mean(m),susie_median=median(s),lmm_median=median(m),
    mean_paired_difference=mean(m-s),median_paired_difference=median(m-s),
    fraction_lower=mean(d<0),fraction_equal=mean(d==0),fraction_higher=mean(d>0),
    signed_rank_statistic=unname(fit$statistic),p_value=fit$p.value,
    rank_biserial=if(length(nz)) sum(ranks*sign(nz))/sum(ranks) else 0,
    sign_test_p=sign_p)
}
wilcox_rows <- do.call(rbind,wilcox_rows)

# A full-distribution diagnostic: compare empirical CDFs over a fixed grid,
# preserving each cell's complete 4,098-dimensional PIP vector when swapping
# method labels. The Monte Carlo null assumes paired method exchangeability
# within independent cells, conditional on the fitted inputs.
grid <- sort(unique(c(0,10^seq(-12,-1,length.out=161),seq(.11,1,by=.01))))
cell_cdf <- function(P) t(vapply(seq_len(nrow(P)),function(i) findInterval(grid,sort(P[i,]))/ncol(P),numeric(length(grid))))
message("Constructing per-cell empirical CDFs from every PIP")
F_S <- cell_cdf(S); F_M <- cell_cdf(M); D <- F_M-F_S
B <- 9999L
set.seed(20260912)
cdf_rows <- list()
permutation_records <- list()
for(scope in names(scopes)) {
  idx <- scopes[[scope]]; differences <- D[idx,,drop=FALSE]
  observed <- max(abs(colMeans(differences)))
  null <- numeric(B)
  for(first in seq.int(1L,B,by=250L)) {
    at <- first:min(first+249L,B)
    signs <- matrix(sample(c(-1,1),length(at)*length(idx),replace=TRUE),nrow=length(at))
    permuted <- signs %*% differences / length(idx)
    null[at] <- apply(abs(permuted),1,max)
  }
  p <- (1+sum(null >= observed-1e-14))/(B+1)
  mean_D <- colMeans(differences)
  peak <- which.max(abs(mean_D))
  cdf_rows[[length(cdf_rows)+1L]] <- data.frame(scope=scope,n_cells=length(idx),
    n_pips_per_method=length(idx)*ncol(S),n_thresholds=length(grid),permutations=B,
    max_absolute_cdf_difference=observed,threshold_at_maximum=grid[peak],
    signed_cdf_difference_at_maximum=mean_D[peak],p_value=p,
    min_signed_cdf_difference=min(mean_D),max_signed_cdf_difference=max(mean_D))
  permutation_records[[scope]] <- null
  message(scope, ": CDF distance = ",signif(observed,5),"; permutation p = ",signif(p,5))
}
cdf_rows <- do.call(rbind,cdf_rows)

tests <- rbind(data.frame(scope=wilcox_rows$scope,test=paste0("Wilcoxon: ",wilcox_rows$metric),p_value=wilcox_rows$p_value),
               data.frame(scope=cdf_rows$scope,test="Paired-cell CDF permutation",p_value=cdf_rows$p_value))
tests$holm_p <- NA_real_
tests$holm_p[tests$scope=="pooled"] <- p.adjust(tests$p_value[tests$scope=="pooled"],"holm")
tests$holm_p[tests$scope!="pooled"] <- p.adjust(tests$p_value[tests$scope!="pooled"],"holm")
write.csv(wilcox_rows,file.path(out,"paired_cell_tests.csv"),row.names=FALSE)
write.csv(cdf_rows,file.path(out,"cdf_permutation_tests.csv"),row.names=FALSE)
write.csv(tests,file.path(out,"multiplicity_adjusted_tests.csv"),row.names=FALSE)
# Reflected Gaussian KDEs retain all values, including zeros and ones, and
# reduce boundary leakage. Common fixed bandwidths make methods comparable.
reflected_density <- function(x,bw,n) {
  d <- density(c(-x,x,2-x),bw=bw,from=0,to=1,n=n,cut=0)
  data.frame(pip=d$x,density=pmax(3*d$y,0))
}
message("Estimating densities using all PIPs, without subsampling")
max_density <- do.call(rbind,lapply(c("SuSiE","susieLMM"),function(method) {
  x <- if(method=="SuSiE") metric_S[,"maximum"] else metric_M[,"maximum"]
  cbind(method=method,reflected_density(x,.02,4096L))
}))
write.csv(max_density,file.path(out,"maximum_pip_density.csv"),row.names=FALSE)
saveRDS(list(cell_names=rownames(S),fold=manifest$fold,metric_S=metric_S,metric_M=metric_M,
             F_S=F_S,F_M=F_M,grid=grid,permutations=permutation_records,session=sessionInfo()),
        file.path(scratch,"test_details.rds"))
print(wilcox_rows[wilcox_rows$scope=="pooled",]);print(tests)
