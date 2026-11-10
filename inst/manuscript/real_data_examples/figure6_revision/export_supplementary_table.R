#!/usr/bin/env Rscript
# Export the adopted Figure 6 results; no preprocessing or model fitting.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE)
if (length(args) != 4L) stop("Usage: export_supplementary_table.R <baseline-csv> <revision-root> <official-rds> <output-csv>")
baseline_path <- normalizePath(args[1], mustWork=TRUE)
root <- normalizePath(args[2], mustWork=TRUE)
official_path <- normalizePath(args[3], mustWork=TRUE)
output <- args[4]
if (baseline_path == normalizePath(output, mustWork=FALSE))
  stop("Keep the baseline separate from the output.")
read_csv <- function(path) read.csv(path, check.names=FALSE,
  stringsAsFactors=FALSE, na.strings=NULL)
baseline <- read_csv(baseline_path)
mapping_path <- file.path(root, "summary/mappings.csv")
mapping <- read_csv(mapping_path)
key <- function(d) paste(trimws(d$Drug), d[["Dose (nM)"]], sep="\t")
stopifnot(nrow(baseline)==752L, nrow(mapping)==752L,
  !anyDuplicated(key(baseline)), !anyDuplicated(key(mapping)),
  !anyDuplicated(mapping$response_name), setequal(key(baseline), key(mapping)))
ix <- match(key(baseline), key(mapping))
stopifnot(length(unique(trimws(baseline$Drug)))==188L,
  identical(sort(unique(baseline[["Dose (nM)"]])), c(10L,100L,1000L,10000L)))

# Sort members and sets for presentation, retaining every returned group.
format_sets <- function(sets) {
  if (!length(sets)) return("")
  formatted <- vapply(sets, function(genes) {
    stopifnot(length(genes)>0L, !anyNA(genes), all(nzchar(genes)))
    paste0("(", paste(sort(genes), collapse=" | "), ")")
  }, "")
  paste(sort(formatted), collapse="; ")
}
parse_sets <- function(x) {
  if (!nzchar(x)) return(list())
  groups <- strsplit(x, "; ", fixed=TRUE)[[1]]
  stopifnot(all(startsWith(groups, "(")), all(endsWith(groups, ")")))
  lapply(substring(groups, 2L, nchar(groups)-1L),
    function(g) strsplit(g, " | ", fixed=TRUE)[[1]])
}
canonical <- function(x) vapply(x, function(s) format_sets(parse_sets(s)), "", USE.NAMES=FALSE)
methods <- c("susieLMM Discoveries"="lmm_mean", "SuSiE Discoveries"="susie_mean",
  "PC-SuSiE Discoveries"="susie_pc",
  "RNA Fingerprinting Discoveries (filtered pipeline)"="RNA Fingerprinting (official)")

# Reconstruct all three regression columns from the saved, keyed fit objects.
fit_columns <- matrix("", nrow(mapping), 3L, dimnames=list(NULL, methods[1:3]))
nonconverged <- integer(3L)
for (i in seq_len(nrow(mapping))) {
  path <- file.path(root, "results", sprintf("fit_%04d.rds", i))
  if (!file.exists(path)) path <- file.path(root, "pilot", sprintf("fit_%04d.rds", i))
  fit <- readRDS(path)
  stopifnot(identical(fit$response, mapping$response_name[i]), fit$task==i)
  for (j in 1:3) {
    model <- fit$models[[methods[j]]]
    stopifnot(!is.null(model), "cs" %in% names(model), length(model$pip)==4098L)
    sets <- lapply(model$cs, function(cs) {
      if (is.numeric(cs)) {
        stopifnot(all(cs==as.integer(cs)), all(cs>=1L & cs<=length(model$pip)))
        cs <- names(model$pip)[cs]
      }
      stopifnot(is.character(cs), all(cs %in% names(model$pip)))
      cs
    })
    fit_columns[i,j] <- format_sets(sets)
    nonconverged[j] <- nonconverged[j] +
      as.integer(!isTRUE(model$converged) ||
        (!is.null(model$outer_converged) && !isTRUE(model$outer_converged)))
  }
}
for (j in 1:3) stopifnot(identical(unname(fit_columns[,j]), canonical(mapping[[methods[j]]])))

official <- readRDS(official_path)
stopifnot(identical(official$response_names, rownames(official$group_results)),
  !anyDuplicated(official$response_names),
  setequal(official$response_names, mapping$response_name))
official_raw <- official$group_results[match(mapping$response_name,
  official$response_names), "all_credible_sets.rna_fingerprinting"]
stopifnot(!anyNA(official_raw))
official_sets <- vapply(official_raw, function(x) {
  if (x %in% c("", "unassigned")) return("")
  format_sets(lapply(strsplit(x, ";", fixed=TRUE)[[1]],
    function(g) strsplit(g, ",", fixed=TRUE)[[1]]))
}, "")
stopifnot(identical(unname(official_sets), canonical(mapping[[methods[4]]])))

out <- baseline[, c("Drug", "Dose (nM)"), drop=FALSE]
for (j in 1:3) out[[names(methods)[j]]] <- fit_columns[ix,j]
out[[names(methods)[4]]] <- official_sets[ix]

# Independently check the exported gene unions against Figure 6 A and C.
script_arg <- commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")]
script_dir <- dirname(normalizePath(sub("--file=", "", script_arg)))
expected <- read_csv(file.path(script_dir, "summary/target_retrieval.csv"))
recurrence <- read_csv(file.path(script_dir, "summary/descriptive_recurrent_genes.csv"))
stats <- lapply(seq_along(methods), function(j) {
  values <- out[[names(methods)[j]]]
  genes <- lapply(values, function(s) unique(unlist(parse_sets(s))))
  by_drug <- lapply(split(seq_len(nrow(out)), trimws(out$Drug)),
    function(idx) unique(unlist(genes[idx])))
  target <- setNames(mapping$target, trimws(mapping$Drug))
  annotations <- lapply(names(by_drug), function(d)
    unique(tolower(trimws(strsplit(target[d], ",", fixed=TRUE)[[1]]))))
  pairs <- combn(seq_along(by_drug), 2L)
  predicted <- apply(pairs, 2L, function(p) length(intersect(by_drug[[p[1]]], by_drug[[p[2]]]))>0L)
  positive <- apply(pairs, 2L, function(p) length(intersect(annotations[[p[1]]], annotations[[p[2]]]))>0L)
  ref <- expected[expected$method==methods[j] & expected$dose=="all", ]
  stopifnot(nrow(ref)==1L, sum(predicted)==ref$predicted_positive,
    sum(positive)==ref$annotated_positive, sum(predicted & positive)==ref$true_positive,
    sum(nzchar(values))==ref$conditions_mapped,
    sum(lengths(by_drug)>0L)==ref$drugs_mapped)
  rr <- recurrence[recurrence$method==methods[j], ]
  for (k in seq_len(nrow(rr)))
    stopifnot(sum(vapply(genes, function(g) rr$gene[k] %in% g, TRUE))==rr$n_conditions[k])
  changed <- if (j<=2) sum(values!=canonical(baseline[[names(methods)[j]]])) else NA_integer_
  data.frame(method=names(methods)[j], conditions_with_discoveries=sum(nzchar(values)),
    compounds_with_discoveries=sum(lengths(by_drug)>0L),
    returned_groups=sum(lengths(lapply(values, parse_sets))),
    changed_conditions_vs_baseline=changed,
    nonconverged=if(j<=3) nonconverged[j] else NA_integer_)
})
stats <- do.call(rbind, stats)
stopifnot(all(nonconverged==0L))
# Write only after all source and manuscript consistency checks have passed.
write.csv(out, output, row.names=FALSE, na="")
stopifnot(identical(read_csv(output), out))
write.csv(stats, sub("\\.csv$", "_validation.csv", output), row.names=FALSE, na="")
print(stats, row.names=FALSE)
cat("Verified 752 conditions against 2256 saved regression results and the released pipeline.\n")
cat("RNA Fingerprinting source:", official$provenance$rna_fingerprinting_commit, "\n")
cat("Slurm export/audit job:", Sys.getenv("SLURM_JOB_ID"), "\n")
cat("Input MD5 fingerprints:\n")
print(tools::md5sum(c(baseline_path, mapping_path, official_path)))
