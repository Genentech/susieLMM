# susieLMM

[Documentation](https://genentech.github.io/susieLMM/) ·
[Package checks](https://github.com/Genentech/susieLMM/actions/workflows/R-CMD-check.yaml) ·
[Coverage reports](https://github.com/Genentech/susieLMM/actions/workflows/test-coverage.yaml)

This repo provides experimental code to extend [susieR](https://github.com/stephenslab/susieR) to settings where we don't have iid samples.

## Installation

The source repository currently requires access. Authorized collaborators can
install it using their GitHub credentials:

```r
# install.packages("remotes")
remotes::install_github("Genentech/susieLMM")
```

The [documentation website](https://genentech.github.io/susieLMM/) is public.
The package is not yet available on CRAN.

## Usage

This package exports one main function `susieLMM(X, y, Sigma, L=10)`. 

Its usage mirrors the original [susie](https://stephenslab.github.io/susieR/reference/susie.html#ref-usage) function, with an extra input `Sigma`. Here `Sigma` should be an `n` by `n` (where `n` is the number of rows in `X` and `y`) positive semidefinite matrix representing the structured covariance among samples (rows) of `y`. Not all optional arguments to the original `susie` function is supported.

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
rmarkdown::render("vignettes/attribute.rmd")
```

Manuscript sources and reproduction workflows are in `inst/manuscript/` in
the repository. They are excluded from the R source package and installation.

## Running tests

Within R, execute `devtools::test()` in the top level directory of this package

## Workflow for package development

1. Document functions via `devtools::document()`
2. Ensure tests pass `devtools::test()`
3. Users: update package via `devtools::install()`

## Automated checks and documentation

GitHub Actions runs package checks on Linux, macOS, and Windows, including
R-devel and the previous R release on Linux. A separate coverage workflow
records overall and per-file coverage in its job summary and uploads an HTML
report and Cobertura XML as private workflow artifacts.

The pkgdown workflow builds and deploys only the generated `docs/` directory to
public GitHub Pages after pushes to `main`. The repository remains private.
The site homepage is `pkgdown/index.md`; tutorials are in `vignettes/`.
Manuscript materials are excluded from the package and the site.

To preview locally, install `pkgdown` and run `pkgdown::build_site()`.
To inspect coverage locally, install `covr` and run `covr::report()`.

Codecov upload is optional: configure the repository's `CODECOV_TOKEN` secret
for a private Codecov project to enable the upload step. Coverage measurement
and downloadable reports work without this external service.

The historical two-group simulation is retained as a descriptive benchmark in
`.github/scripts/benchmark-two-group.R`. It is not a CI assertion of superiority
over ordinary SuSiE; unit tests instead check mathematical invariants such as
equivalent fits after jointly permuting observations and covariance.
