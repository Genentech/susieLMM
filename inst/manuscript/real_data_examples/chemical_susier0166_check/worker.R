#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: worker.R <check-index> <processed-data-rds> <output-dir>")
}

check_index <- as.integer(args[[1]])
data_path <- normalizePath(args[[2]], mustWork = TRUE)
output_dir <- args[[3]]

suppressPackageStartupMessages({
  library(susieR)
  library(susieLMM)
})

required_versions <- c(susieR = "0.16.6", susieLMM = "0.0.18")
observed_versions <- vapply(names(required_versions), function(package) {
  as.character(utils::packageVersion(package))
}, character(1))
if (!identical(unname(observed_versions), unname(required_versions))) {
  stop(
    "Required susieR/susieLMM versions are ",
    paste(required_versions, collapse = "/"),
    "; observed ", paste(observed_versions, collapse = "/"), "."
  )
}

checks <- data.frame(
  Drug = c(
    "Trichostatin A (TSA)",
    "CUDC-907",
    "Droxinostat",
    "Bosutinib (SKI-606)",
    "Crizotinib (PF-02341066)",
    "Dasatinib",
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

dat <- readRDS(data_path)
meta <- dat$Y_meta
meta_drug <- trimws(as.character(meta$product_name))
check_drug <- trimws(check$Drug)
match_index <- which(meta_drug == check_drug & as.numeric(meta$dose) == check$Dose)
if (length(match_index) != 1L) {
  stop("Expected exactly one Y column for ", check$Drug, " at ", check$Dose,
       " nM; found ", length(match_index), ".")
}

X <- dat$X
y <- dat$Y[, match_index]
Sigma <- dat$Sigma
gene_names <- colnames(X)
target_index <- match(check$Gene, gene_names)
if (is.na(target_index)) {
  stop("Target gene ", check$Gene, " is absent from X.")
}

capture_fit <- function(code) {
  warnings <- character()
  started <- proc.time()[["elapsed"]]
  value <- withCallingHandlers(
    code,
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  list(
    value = value,
    warnings = unique(warnings),
    elapsed_seconds = proc.time()[["elapsed"]] - started
  )
}

summarize_model <- function(model, target_index, gene_names) {
  cs <- model$sets$cs
  if (is.null(cs)) {
    cs <- list()
  }
  cs_genes <- lapply(cs, function(indices) sort(gene_names[indices]))
  list(
    target_pip = unname(model$pip[target_index]),
    target_in_cs = any(vapply(cs, function(indices) target_index %in% indices, logical(1))),
    n_cs = length(cs),
    cs_genes = cs_genes,
    converged = isTRUE(model$converged),
    n_iter = model$niter,
    final_elbo = if (length(model$elbo)) utils::tail(model$elbo, 1) else NA_real_
  )
}

message("Running ordinary SuSiE for ", check$Drug, " at ", check$Dose, " nM")
susie_run <- capture_fit(susieR::susie(X, y, L = 20, verbose = FALSE))

message("Running susieLMM for ", check$Drug, " at ", check$Dose, " nM")
lmm_run <- capture_fit(susieLMM::susieLMM(
  X = X,
  y = y,
  Sigma = Sigma,
  L = 20,
  diagnostics = FALSE,
  verbose = FALSE
))

result <- list(
  check_index = check_index,
  drug = check$Drug,
  dose_nM = check$Dose,
  target_gene = check$Gene,
  response_column = colnames(dat$Y)[match_index],
  data_sha256 = {
    output <- system2("sha256sum", shQuote(data_path), stdout = TRUE)
    strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
  },
  package_versions = observed_versions,
  susie = c(
    summarize_model(susie_run$value, target_index, gene_names),
    list(warnings = susie_run$warnings, elapsed_seconds = susie_run$elapsed_seconds)
  ),
  susieLMM = c(
    summarize_model(lmm_run$value$model, target_index, gene_names),
    list(
      sigma2 = lmm_run$value$sigma2,
      sigma_g2 = lmm_run$value$sigma_g2,
      warnings = lmm_run$warnings,
      elapsed_seconds = lmm_run$elapsed_seconds
    )
  )
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, sprintf("check_%02d.rds", check_index))
saveRDS(result, output_path)
message("Saved ", normalizePath(output_path))
