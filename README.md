# susieLMM

| **Documentation** | **Build Status** | **Code Coverage** |
|:---:|:---:|:---:|
| [![docs](https://genentech.github.io/susieLMM/badges/docs.svg)](https://genentech.github.io/susieLMM/) | [![build](https://genentech.github.io/susieLMM/badges/checks.svg)](https://github.com/Genentech/susieLMM/actions/workflows/R-CMD-check.yaml) | [![coverage](https://genentech.github.io/susieLMM/badges/coverage.svg)](https://github.com/Genentech/susieLMM/actions/workflows/test-coverage.yaml) |

Sparse regression with correlated observations using the **Sum of Single Effects linear mixed model**.

susieLMM extends [SuSiE (susieR)](https://github.com/stephenslab/susieR) to observations with a supplied covariance structure. It fits

$$
y = X\beta + g + \epsilon, \qquad
g \sim N(0, \sigma_g^2 \Sigma), \qquad
\epsilon \sim N(0, \sigma^2 I),
$$

with independent random effects $g$ and noise $\epsilon$, and a sum-of-single-effects prior on $\beta$. The user provides the design matrix $X$, response vector $y$, and covariance structure $\Sigma$ among observations. The package estimates the sparse regression coefficients $\beta$ and the variance components $\sigma_g^2$ and $\sigma^2$.

## Installation

Install susieLMM from GitHub.

```r
# install.packages("remotes")
remotes::install_github("Genentech/susieLMM")
```

The package is not yet available on CRAN.

## Usage

Refer to the [online documentation](https://genentech.github.io/susieLMM/) for
usage instructions, examples, and the function reference.

## Example

### Simulate data

We recreate a simulation from Section 3.1 of the paper: $n=p=1000$, 100 independent blocks of size 10, and within-block correlation 0.7. Each column of `X` is drawn independently from $N(0, \Sigma)$. Ten causal predictors have $N(0,1)$ effects. The response is $y=X\beta+g+\epsilon$, where $g \sim N(0,4\Sigma)$ and $\epsilon \sim N(0,I)$ are independent. 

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
fit <- susieLMM(X, y, Sigma, L = 20) # The reported h2 is the estimated fraction of residual variance attributable to the structured component.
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

Red points indicate simulated causal predictors. Circle dots represent inclusion in a credible sets. We can summarize its result as follows:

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
#          credible_sets false_sets missed_causal
# susieLMM             6          0             4
# SuSiE                9          3             4
```

Thus, ordinary SuSiE included 3 false positives, and susieLMM eliminated them. Both methods missed 4 causal predictors.  

## Running tests

Within R, execute `devtools::test()` in the top level directory of this package

## Workflow for package development

1. Document functions via `devtools::document()`
2. Ensure tests pass `devtools::test()`
3. Users: update package via `devtools::install()`


## Citation

If you use `susieLMM`, please cite:

Chu, B. B., Subramaniam, M., Carlos, S. M., Xie, S., Forrest, W. F., & Yeung, J. (2026). *susieLMM* improves statistical power and reduces false positives in RNA fingerprinting. *bioRxiv*. https://www.biorxiv.org/content/10.64898/2026.12.07.772064v1
