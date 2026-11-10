#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(
    "Usage: worker_delta_sensitivity.R <check-index> <processed-data-rds> ",
    "<baseline-result-dir> <output-dir>"
  )
}

check_index <- as.integer(args[[1]])
data_path <- normalizePath(args[[2]], mustWork = TRUE)
baseline_dir <- normalizePath(args[[3]], mustWork = TRUE)
output_dir <- args[[4]]

suppressPackageStartupMessages({
  library(susieR)
  library(susieLMM)
})

required_versions <- c(susieR = "0.16.6", susieLMM = "0.0.18")
observed_versions <- vapply(names(required_versions), function(package) {
  as.character(utils::packageVersion(package))
}, character(1))
if (!identical(unname(observed_versions), unname(required_versions))) {
  stop("Unexpected package versions: ", paste(observed_versions, collapse = "/"))
}

checks <- data.frame(
  Drug = c(
    "Trichostatin A (TSA)", "CUDC-907", "Droxinostat",
    "Bosutinib (SKI-606)", "Crizotinib (PF-02341066)", "Dasatinib",
    "Trametinib (GSK1120212)"
  ),
  Dose = c(1000, 10000, 10000, 10, 1000, 10000, 10),
  Gene = c("BAP1", "SUDS3", "SUDS3", "BCR", "BCR", "BCR", "BCR"),
  stringsAsFactors = FALSE
)
if (is.na(check_index) || check_index < 1L || check_index > nrow(checks)) {
  stop("check-index must be between 1 and ", nrow(checks), ".")
}
check <- checks[check_index, , drop = FALSE]

# Construct an in-memory copy of susieLMM 0.0.18 with only the hard-coded
# delta search ceiling changed. Keeping the package function otherwise exact
# makes this a focused numerical-bound sensitivity analysis.
make_wide_bound_fit <- function(delta_upper = 1e8) {
  fit_function <- susieLMM::susieLMM
  body_lines <- deparse(body(fit_function), width.cutoff = 500L)
  pattern <- "interval = c\\(0, 1e\\+06\\)"
  hits <- grep(pattern, body_lines)
  if (length(hits) != 1L) {
    stop("Could not uniquely locate the susieLMM 0.0.18 delta bound.")
  }
  body_lines[hits] <- sub(
    pattern,
    paste0("interval = c(0, ", format(delta_upper, scientific = TRUE), ")"),
    body_lines[hits]
  )
  body(fit_function) <- parse(text = paste(body_lines, collapse = "\n"))[[1]]
  environment(fit_function) <- asNamespace("susieLMM")
  fit_function
}

dat <- readRDS(data_path)
meta_drug <- trimws(as.character(dat$Y_meta$product_name))
match_index <- which(
  meta_drug == trimws(check$Drug) & as.numeric(dat$Y_meta$dose) == check$Dose
)
if (length(match_index) != 1L) {
  stop("Expected exactly one matching response; found ", length(match_index), ".")
}
target_index <- match(check$Gene, colnames(dat$X))
if (is.na(target_index)) stop("Target gene is absent from X: ", check$Gene)

warnings <- character()
wide_fit <- withCallingHandlers(
  make_wide_bound_fit(1e8)(
    X = dat$X,
    y = dat$Y[, match_index],
    Sigma = dat$Sigma,
    L = 20,
    diagnostics = FALSE,
    verbose = FALSE
  ),
  warning = function(condition) {
    warnings <<- c(warnings, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }
)

format_cs <- function(model) {
  cs <- model$sets$cs
  if (is.null(cs)) return("")
  sets <- vapply(cs, function(indices) {
    paste0("(", paste(sort(colnames(dat$X)[indices]), collapse = " | "), ")")
  }, character(1))
  paste(sort(sets), collapse = "; ")
}

baseline <- readRDS(file.path(baseline_dir, sprintf("check_%02d.rds", check_index)))
result <- list(
  check_index = check_index,
  target_gene = check$Gene,
  drug = check$Drug,
  dose_nM = check$Dose,
  package_versions = observed_versions,
  baseline_delta_upper = 1e6,
  wide_delta_upper = 1e8,
  baseline_target_pip = baseline$susieLMM$target_pip,
  wide_target_pip = unname(wide_fit$model$pip[target_index]),
  baseline_target_in_cs = baseline$susieLMM$target_in_cs,
  wide_target_in_cs = any(vapply(
    wide_fit$model$sets$cs,
    function(indices) target_index %in% indices,
    logical(1)
  )),
  baseline_cs = {
    old_sets <- baseline$susieLMM$cs_genes
    if (!length(old_sets)) "" else paste(sort(vapply(old_sets, function(genes) {
      paste0("(", paste(sort(genes), collapse = " | "), ")")
    }, character(1))), collapse = "; ")
  },
  wide_cs = format_cs(wide_fit$model),
  wide_sigma2 = wide_fit$sigma2,
  wide_sigma_g2 = wide_fit$sigma_g2,
  wide_delta = wide_fit$sigma_g2 / wide_fit$sigma2,
  wide_converged = isTRUE(wide_fit$model$converged),
  warnings = unique(warnings)
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(result, file.path(output_dir, sprintf("sensitivity_%02d.rds", check_index)))
print(result)
