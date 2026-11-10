# susieLMM

This repo provides experimental code to extend [susieR](https://github.com/stephenslab/susieR) to settings where we don't have iid samples.

## Installation

Git clone this repository. Then, within R, run
```
devtools::install("susieLMM")
```

## Usage

The main fitting function is `susieLMM(X, y, Sigma, L=10)`. Its usage mirrors `susie(X, y, L=10)`, with an extra input `Sigma`. Here `Sigma` should be an `n` by `n` positive semidefinite matrix representing the structured covariance among samples. We recommend scaling it as `Sigma / mean(diag(Sigma))`.

The progress output reports `h2`, the fraction of residual variance attributed to the structured component encoded by `Sigma`. With the recommended scaling, `h2 = sigma_g2 / (sigma_g2 + sigma2)`. For general scaling, let `m = mean(diag(Sigma))`; then `h2 = m * sigma_g2 / (m * sigma_g2 + sigma2)`. The variance ratio `delta = sigma_g2 / sigma2` is still stored in the fit history.

### Simulate data

We use one replicate of the Block setting in Section 3.1 of the paper:
$n=p=1000$, 100 independent blocks of size 10, and within-block correlation
0.7. Each design column is drawn independently from $N(0, \Sigma)$, then
centered and scaled. Ten randomly selected predictors have $N(0,1)$ effects.
The response is $y=X\beta+g+\epsilon$, where $g \sim N(0,4\Sigma)$ and
$\epsilon \sim N(0,I)$ are independent of each other and of the design.
The true covariance is supplied to susieLMM; the structured component accounts
for 80% of marginal residual variance.

```R
library(susieLMM)
library(susieR)
library(MASS)

set.seed(42)
n <- 1000
p <- 1000
k <- 10
block_size <- 10
rho <- 0.7
sigma_g2 <- 4
sigma2 <- 1

block <- rep(seq_len(n / block_size), each = block_size)
Sigma <- outer(block, block, "==") * rho
diag(Sigma) <- 1

# Each column is an independent N(0, Sigma) draw before standardization.
X <- t(mvrnorm(p, mu = rep(0, n), Sigma = Sigma))
X <- scale(X)

causal <- sample(seq_len(p), k)
beta <- numeric(p)
beta[causal] <- rnorm(k)
g <- as.numeric(mvrnorm(1, mu = rep(0, n), Sigma = sigma_g2 * Sigma))
y <- as.numeric(X %*% beta + g + rnorm(n, sd = sqrt(sigma2)))
```

### Fit susieLMM

```R
fit <- susieLMM(X, y, Sigma, L = 20, verbose = FALSE)
summary(fit)
susie_plot(fit$model, y = "PIP", b = beta, main = "susieLMM")
```

![susieLMM PIPs for the block-covariance simulation](man/figures/susielmm.png)

### Compare with ordinary SuSiE

```R
fit_susie <- susie(X, y, L = 20)
summary(fit_susie)
susie_plot(fit_susie, y = "PIP", b = beta, main = "Ordinary SuSiE")
```

![Ordinary SuSiE PIPs for the block-covariance simulation](man/figures/susie.png)

Red points indicate simulated causal predictors. We can evaluate the credible
sets using the known truth: a false set contains no causal predictor, and a
missed causal predictor appears in none of the returned sets. These counts
are computed from the fits and can vary with package versions.

```R
cs_summary <- function(model, causal) {
  cs <- model$sets$cs
  covered <- unique(unlist(cs, use.names = FALSE))
  data.frame(
    credible_sets = length(cs),
    false_sets = sum(vapply(cs, function(s) !any(s %in% causal), logical(1))),
    missed_causal = sum(!causal %in% covered)
  )
}
rbind(
  susieLMM = cs_summary(fit$model, causal),
  SuSiE = cs_summary(fit_susie, causal)
)
```

## Notebooks

- [Getting started](vignettes/getting-started.rmd): simulate correlated samples,
  fit `susieLMM`, inspect PIPs and credible sets, and make predictions.
- [Row-level attribution](vignettes/attribute.rmd): inspect which rows support
  each selected effect, including an example with similar predictors.

These notebooks are kept in the repository and are not built during package
installation. With `susieLMM`, `MASS`, and `rmarkdown` installed, render the
basic example from the repository root:

```R
rmarkdown::render("vignettes/getting-started.rmd")
```

Manuscript sources and reproduction workflows are in `inst/manuscript/` in
the repository. They are excluded from the R source package and installation.

## Running tests

Within R, execute `devtools::test()` in the top level directory of this package

## Workflow for package development

1. Document functions via `devtools::document()`
2. Ensure tests pass `devtools::test()`
3. Users: update package via `devtools::install()`
