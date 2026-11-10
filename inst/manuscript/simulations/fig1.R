#!/usr/bin/env Rscript

# Reproduce manuscript Figure 1 from a single paired simulation.

suppressPackageStartupMessages(library(susieR))

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
repo_root <- normalizePath(file.path(dirname(script_file), "..", "..", ".."))

if (!file.exists(file.path(repo_root, "DESCRIPTION"))) {
  stop("Could not locate the susieLMM package root.")
}
if (requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(repo_root, quiet = TRUE)
} else {
  suppressPackageStartupMessages(library(susieLMM))
}

credible_set_metrics <- function(fit, causal) {
  sets <- fit$sets$cs
  if (is.null(sets) || length(sets) == 0L) {
    return(c(total = 0, false = 0, power = 0, fdp = 0))
  }
  false <- sum(!vapply(sets, function(set) any(set %in% causal), logical(1)))
  covered <- intersect(unique(unlist(sets, use.names = FALSE)), causal)
  c(
    total = length(sets),
    false = false,
    power = length(covered) / length(causal),
    fdp = false / length(sets)
  )
}

set.seed(2026)
n <- 1000L
p <- 1000L
block_size <- 10L
n_blocks <- n / block_size
rho <- 0.7
n_causal <- 10L
sigma_g2 <- 4
sigma_e2 <- 1
L <- 20L
block <- rep(seq_len(n_blocks), each = block_size)

# Every design column is an independent N(0, Sigma) draw.
block_component <- matrix(rnorm(n_blocks * p), n_blocks, p)
individual_component <- matrix(rnorm(n * p), n, p)
X <- sqrt(rho) * block_component[block, , drop = FALSE] +
  sqrt(1 - rho) * individual_component
X <- scale(X)

causal <- sample(seq_len(p), n_causal)
beta <- numeric(p)
beta[causal] <- sample(c(-1, 1), n_causal, replace = TRUE) *
  runif(n_causal, 0.5, 1)

# The random effect is an independent draw from the same row covariance.
g_unit <- sqrt(rho) * rnorm(n_blocks)[block] +
  sqrt(1 - rho) * rnorm(n)
epsilon_unit <- rnorm(n)
y <- as.vector(
  X %*% beta + sqrt(sigma_g2) * g_unit + sqrt(sigma_e2) * epsilon_unit
)

Sigma <- outer(block, block, "==") * rho
diag(Sigma) <- 1

message("Fitting ordinary SuSiE...")
fit_susie <- susieR::susie(
  X, y,
  L = L,
  standardize = FALSE,
  verbose = FALSE
)

message("Fitting susieLMM with the population row correlation...")
fit_lmm <- susieLMM(
  X, y, Sigma,
  L = L,
  standardize = FALSE,
  diagnostics = FALSE,
  verbose = FALSE
)

susie_metrics <- credible_set_metrics(fit_susie, causal)
lmm_metrics <- credible_set_metrics(fit_lmm$model, causal)

# Guard against silent changes in software or random-number behavior altering
# the illustrative replicate selected for the manuscript.
stopifnot(
  identical(unname(susie_metrics[c("total", "false")]), c(11, 3)),
  isTRUE(all.equal(unname(susie_metrics["power"]), 0.8)),
  identical(unname(lmm_metrics[c("total", "false")]), c(10, 0)),
  isTRUE(all.equal(unname(lmm_metrics["power"]), 1))
)

pip_threshold <- 0.9
panel_title <- function(label, pip) {
  false_positive <- sum(pip >= pip_threshold & beta == 0)
  false_negative <- sum(pip < pip_threshold & beta != 0)
  sprintf(
    "%s: %d false positives, %d false negatives",
    label, false_positive, false_negative
  )
}

output_file <- file.path(repo_root, "inst", "manuscript", "figures", "Figure1.pdf")
output_png <- file.path(repo_root, "inst", "manuscript", "figures", "Figure1.png")
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

device_open <- FALSE
on.exit(if (device_open) grDevices::dev.off(), add = TRUE)
grDevices::pdf(output_file, width = 10, height = 4, pointsize = 14)
device_open <- TRUE
graphics::par(
  mfrow = c(1, 2),
  mar = c(3.6, 3.8, 2.5, 0.8),
  mgp = c(2.3, 0.7, 0),
  tcl = -0.3
)
susieR::susie_plot(
  fit_susie,
  y = "PIP",
  b = beta,
  main = panel_title("SuSiE", fit_susie$pip),
  cex.main = 0.8
)
susieR::susie_plot(
  fit_lmm$model,
  y = "PIP",
  b = beta,
  main = panel_title("susieLMM", fit_lmm$model$pip),
  cex.main = 0.8
)
grDevices::dev.off()
device_open <- FALSE

grDevices::png(
  output_png,
  width = 10,
  height = 4,
  units = "in",
  res = 300,
  pointsize = 14
)
device_open <- TRUE
graphics::par(
  mfrow = c(1, 2),
  mar = c(3.6, 3.8, 2.5, 0.8),
  mgp = c(2.3, 0.7, 0),
  tcl = -0.3
)
susieR::susie_plot(
  fit_susie,
  y = "PIP",
  b = beta,
  main = panel_title("SuSiE", fit_susie$pip),
  cex.main = 0.8
)
susieR::susie_plot(
  fit_lmm$model,
  y = "PIP",
  b = beta,
  main = panel_title("susieLMM", fit_lmm$model$pip),
  cex.main = 0.8
)
grDevices::dev.off()
device_open <- FALSE

message(
  sprintf(
    "SuSiE: %.0f%% power, %d/%d false credible sets (FDP %.3f)",
    100 * susie_metrics[["power"]], susie_metrics[["false"]],
    susie_metrics[["total"]], susie_metrics[["fdp"]]
  )
)
message(
  sprintf(
    "susieLMM: %.0f%% power, %d/%d false credible sets (FDP %.3f)",
    100 * lmm_metrics[["power"]], lmm_metrics[["false"]],
    lmm_metrics[["total"]], lmm_metrics[["fdp"]]
  )
)
message("Wrote ", output_file, " and ", output_png)
