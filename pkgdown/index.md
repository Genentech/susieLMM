# susieLMM

Sparse regression with correlated observations using the **Sum of Single Effects
linear mixed model**.

`susieLMM` extends [SuSiE](https://stephenslab.github.io/susieR/) to observations
with a supplied covariance structure. It fits

$$y = X\beta + g + \epsilon, \qquad
g \sim N(0, \sigma_g^2 \Sigma), \qquad
\epsilon \sim N(0, \sigma^2 I).$$

The package estimates sparse regression effects and variance components, and
returns posterior inclusion probabilities (PIPs) and credible sets through its
underlying SuSiE fit. It also provides predictions and row-level attribution
diagnostics to help explain individual selections.

## Get started

Follow the [getting-started tutorial](articles/getting-started.html) to simulate
correlated observations, fit a model, and inspect PIPs and credible sets.
The [row-level attribution tutorial](articles/attribute.html) shows how to
inspect which observations contribute to a selection.

## Installation

The documentation is public; the source repository currently requires access.
Authorized collaborators can install the development version with:

```r
# install.packages("remotes")
remotes::install_github("Genentech/susieLMM")
```

Authenticate with GitHub using an account that has repository access. The package
has not yet been released on CRAN.

## Quick example

```r
library(susieLMM)

set.seed(1)
X <- matrix(rnorm(40 * 10), 40, 10)
Sigma <- 0.8 * diag(40) + 0.2
y <- 2 * X[, 1] + rnorm(40)

fit <- susieLMM(X, y, Sigma, L = 2, verbose = FALSE)
summary(fit)
fit$model$pip
fit$model$sets$cs
predict(fit, X = X, type = "fixed")
```

`Sigma` describes covariance among observations: its rows and columns must match
the row order of `X` and `y`. It is supplied or estimated separately, and can be
scaled to have mean diagonal one. See the [function reference](reference/susieLMM.html)
for details and the full set of fitting controls.

## Learn more

* [Functions](reference/index.html): model fitting, predictions, and diagnostics.
* [Vignettes](articles/index.html): worked examples with simulated data.
* [News](news/index.html): changes in each release.

## Support

Repository collaborators can [report a bug](https://github.com/Genentech/susieLMM/issues).
For access or other questions, contact [Benjamin Chu](mailto:chu.benjamin@gene.com).
