#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop(paste(
    "Usage: full_pipeline.R <gwps-library> <processed-data-rds> <pc-data-rds>",
    "<rna-fingerprinting-source-dir> <output-rds>"
  ))
}

gwps_lib <- normalizePath(args[[1]], mustWork = TRUE)
processed_path <- normalizePath(args[[2]], mustWork = TRUE)
pc_path <- normalizePath(args[[3]], mustWork = TRUE)
source_dir <- normalizePath(args[[4]], mustWork = TRUE)
output_path <- args[[5]]
.libPaths(c(gwps_lib, .libPaths()))

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(pbmcapply)
  library(RNAFingerprinting)
})

expected_commit <- "4004c8d04c41cdccff22b982411121cc574d5ed1"
observed_commit <- system2(
  "git",
  c("-C", shQuote(source_dir), "rev-parse", "HEAD"),
  stdout = TRUE
)[[1]]
if (observed_commit != expected_commit) {
  stop("Expected RNA Fingerprinting commit ", expected_commit,
       "; observed ", observed_commit, ".")
}

sha256_file <- function(path) {
  output <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(output[[1]], "[[:space:]]+")[[1]][[1]]
}

message("Loading PC-corrected responses and the current fingerprint matrix")
current <- readRDS(processed_path)
pc <- readRDS(pc_path)
X <- current$X
Y_pc <- pc$Y_pc
if (!identical(rownames(X), rownames(Y_pc))) {
  stop("X and PC-corrected response gene orders do not match.")
}
if (pc$provenance$rna_fingerprinting_commit != expected_commit) {
  stop("PC-preparation source commit does not match the requested pipeline source.")
}

message("Loading and validating the full GWPS fingerprint distributions")
gwps_index <- utils::data(package = "gwps")$results
fingerprint_items <- gwps_index[
  grepl("^gwps_fingerprints[0-9]+$", gwps_index[, "Item"]),
  "Item"
]
fingerprint_number <- function(x) as.integer(sub("^gwps_fingerprints", "", x))
fingerprint_items <- fingerprint_items[order(fingerprint_number(fingerprint_items))]
if (length(fingerprint_items) != 10L) {
  stop("Expected ten GWPS fingerprint objects; found ", length(fingerprint_items), ".")
}

all_dists <- vector("list", ncol(X))
names(all_dists) <- colnames(X)
raw_gene_index <- NULL
max_lambda_difference <- 0

for (item in fingerprint_items) {
  item_env <- new.env(parent = emptyenv())
  utils::data(list = item, package = "gwps", envir = item_env)
  part <- get(item, envir = item_env, inherits = FALSE)
  if (!is.list(part) || length(part) != 2L) {
    stop("Unexpected GWPS fingerprint object structure in ", item, ".")
  }
  lambda_part <- part[[1]]
  dist_part <- part[[2]]

  if (is.null(raw_gene_index)) {
    symbols <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = rownames(lambda_part),
      keytype = "ENSEMBL",
      column = "SYMBOL"
    )
    keep_symbols <- which(!is.na(symbols) & !duplicated(symbols))
    symbol_index <- match(rownames(X), unname(symbols[keep_symbols]))
    if (anyNA(symbol_index)) {
      stop("Could not map every analysis gene back to the released GWPS rows.")
    }
    raw_gene_index <- keep_symbols[symbol_index]
  }

  fingerprint_index <- match(colnames(lambda_part), colnames(X))
  if (anyNA(fingerprint_index)) {
    stop("GWPS fingerprint columns in ", item, " do not match the processed X.")
  }
  lambda_subset <- lambda_part[raw_gene_index, , drop = FALSE]
  observed_difference <- max(abs(lambda_subset - X[, fingerprint_index, drop = FALSE]))
  max_lambda_difference <- max(max_lambda_difference, observed_difference)
  if (observed_difference > 1e-12) {
    stop("Released GWPS Lambdas do not reproduce processed X in ", item,
         "; max difference = ", observed_difference, ".")
  }

  transformed_dists <- lapply(dist_part, function(dist) {
    answer <- dist[raw_gene_index, , drop = FALSE]
    rownames(answer) <- rownames(X)
    answer
  })
  all_dists[fingerprint_index] <- transformed_dists
  rm(item_env, part, lambda_part, dist_part, lambda_subset, transformed_dists)
  gc()
}

if (any(vapply(all_dists, is.null, logical(1)))) {
  stop("At least one GWPS fingerprint uncertainty distribution is missing.")
}

# This function is the released RNA Fingerprinting `classify()` implementation
# beginning immediately after its control-PC residualization and group
# aggregation. Keeping the downstream code unchanged lets us reuse the exact
# PC-corrected group responses while avoiding a second SCTransform pass.
classify_grouped_responses <- function(
    w.residual,
    fingerprints,
    top = 100,
    mc.cores = 1
) {
  Lambdas <- fingerprints$Lambdas
  dists <- fingerprints$dists
  if (is.null(top)) {
    top <- ncol(Lambdas)
  }
  top <- min(c(top, ncol(Lambdas)))
  features <- rownames(Lambdas)
  if (!identical(features, rownames(w.residual))) {
    stop("Grouped response and fingerprint gene orders do not match.")
  }

  message("Preparing fingerprint-uncertainty calibration draws")
  newLambdas <- lapply(1:50, function(x) {
    newL <- sapply(1:ncol(Lambdas), function(k) {
      stats::rnorm(
        length(features),
        dists[[colnames(Lambdas)[k]]][, 1],
        dists[[colnames(Lambdas)[k]]][, 2]
      )
    })
    colnames(newL) <- colnames(Lambdas)
    newL
  })
  Sxx <- lapply(1:50, function(x) {
    newSxx <- colSums(newLambdas[[x]] * newLambdas[[x]])
    names(newSxx) <- colnames(Lambdas)
    newSxx
  })
  store_cor <- stats::cor(Lambdas)

  message("Running the released group-level RNA Fingerprinting pipeline")
  sus <- pbmcapply::pbmclapply(seq_len(ncol(w.residual)), function(x) {
    crs <- c(abs(stats::cor(w.residual[, x], Lambdas)))
    filter <- colnames(Lambdas)[order(crs, decreasing = TRUE)[1:top]]
    dummy <- dummy_vars <- NULL

    mod <- RNAFingerprinting:::susie_plus(
      X = Lambdas[, filter],
      y = w.residual[, x],
      S = dummy,
      varS = dummy_vars,
      standardize = FALSE,
      L = 10,
      intercept = FALSE,
      max_iter = 5000,
      estimate_prior_method = "optim"
    )
    rownames(mod$alpha) <- rownames(mod$mu) <- names(mod$lbf) <-
      names(mod$V) <- paste0("cs", seq_len(nrow(mod$alpha)))
    keep_cs <- names(mod$lbf)[which(mod$lbf >= 0.1 * max(mod$lbf) & mod$V > 0)]
    if (length(keep_cs) > 0) {
      cs_sets <- RNAFingerprinting:::get_credible_sets(
        mod$alpha[keep_cs, , drop = FALSE], store_cor, 0.95
      )
    } else {
      cs_sets <- list()
    }

    if (length(cs_sets) == 0) {
      list("unassigned")
    } else {
      alpha <- RNAFingerprinting:::calibrate(
        w.residual[, x], mod, keep_cs, Lambdas[, filter],
        filter, newLambdas, Sxx
      )
      cs_sets <- RNAFingerprinting:::get_credible_sets(alpha, store_cor, 0.95)

      prt_sets <- list()
      keep_prt <- c()
      lbf <- mod$lbf[names(cs_sets)]
      if (length(cs_sets) > 1) {
        cs_sets <- cs_sets[order(lbf, decreasing = TRUE)]
        for (cs in cs_sets) {
          if (length(prt_sets) == 0) {
            prt_sets[[1]] <- cs
          } else {
            unplaced <- TRUE
            cnter <- 0
            while (unplaced & cnter < length(prt_sets)) {
              cnter <- cnter + 1
              cr <- median(abs(store_cor[prt_sets[[cnter]], cs]))
              if (cr >= 0.1) {
                prt_sets[[cnter]] <- c(prt_sets[[cnter]], cs)
                keep_prt <- c(keep_prt, cnter)
                unplaced <- FALSE
              }
            }
            if (unplaced) {
              prt_sets[[length(prt_sets) + 1]] <- cs
            }
          }
        }
        keep_prt <- unique(keep_prt)
        keep_prt <- keep_prt[vapply(keep_prt, function(f) {
          length(unique(prt_sets[[f]])) > 1
        }, logical(1))]
        prt_sets <- lapply(keep_prt, function(f) unique(prt_sets[[f]]))
      }

      if (length(cs_sets) == 0) {
        return(list("unassigned"))
      } else if (length(prt_sets) == 0) {
        return(RNAFingerprinting:::post_process_cs(
          cs_sets,
          mod$mu[names(cs_sets), , drop = FALSE],
          lbf[names(cs_sets)]
        ))
      } else {
        hold <- list()
        Lam2 <- Lambdas[, filter]
        for (prt in prt_sets) {
          Lj <- Lambdas[, prt]
          lamj <- rowMeans(Lj)
          sj <- sqrt(rowSums(sapply(prt, function(x) dists[[x]][, 2]^2))) /
            length(prt)
          lam <- rbind(lamj, sj)
          hold[[length(hold) + 1]] <- lam
          Lam2 <- cbind(lam[1, ], Lam2)
          colnames(Lam2)[1] <- names(hold)[[length(hold)]] <- paste(prt, collapse = "_")
        }

        mod <- RNAFingerprinting:::susie_plus(
          X = Lam2,
          y = w.residual[, x],
          S = dummy,
          varS = dummy_vars,
          standardize = FALSE,
          L = 10,
          intercept = FALSE,
          max_iter = 5000,
          estimate_prior_method = "optim"
        )
        rownames(mod$alpha) <- rownames(mod$mu) <- names(mod$lbf) <-
          names(mod$V) <- paste0("cs", seq_len(nrow(mod$alpha)))
        keep_cs <- names(mod$lbf)[which(mod$lbf >= 0.1 * max(mod$lbf) & mod$V > 0)]
        alpha <- RNAFingerprinting:::calibrate(
          w.residual[, x], mod, keep_cs, Lam2,
          filter, newLambdas, Sxx, hold
        )

        store_cor2 <- array(0, dim = rep(length(filter) + length(prt_sets), 2))
        colnames(store_cor2) <- rownames(store_cor2) <- colnames(Lam2)
        store_cor2[colnames(Lambdas[, filter]), colnames(Lambdas[, filter])] <-
          store_cor[colnames(Lambdas[, filter]), colnames(Lambdas[, filter])]
        extra_cor <- stats::cor(Lam2[, seq_len(length(prt_sets)), drop = FALSE], Lam2)
        store_cor2[rownames(extra_cor), colnames(extra_cor)] <- extra_cor
        store_cor2[colnames(extra_cor), rownames(extra_cor)] <- t(extra_cor)
        cs_sets <- RNAFingerprinting:::get_credible_sets(alpha, store_cor2, 0.95)
        lbf <- mod$lbf[names(cs_sets)]

        if (length(cs_sets) == 0) {
          return(list("unassigned"))
        } else {
          cs_sets <- cs_sets[order(lbf, decreasing = TRUE)]
          return(RNAFingerprinting:::post_process_cs(
            cs_sets,
            mod$mu[names(cs_sets), , drop = FALSE],
            lbf[names(cs_sets)]
          ))
        }
      }
    }
  }, mc.cores = mc.cores)

  assignment <- sapply(sus, function(x) x[[1]])
  first <- sub(";.*$", "", assignment)
  maxp <- sub(",.*$", "", first)
  full_lbf <- lapply(seq_along(sus), function(x) {
    if (first[x] == "unassigned") NA else sus[[x]][[2]]
  })
  top_lbf <- sapply(full_lbf, function(x) round(x[1], 2))
  full_lbf <- sapply(full_lbf, function(x) paste(round(x, 2), collapse = ";"))
  full_signs <- sapply(seq_along(sus), function(x) {
    if (first[x] == "unassigned") NA else sus[[x]][[3]]
  })
  names(maxp) <- names(first) <- names(assignment) <- colnames(w.residual)
  names(full_lbf) <- names(top_lbf) <- names(full_signs) <- colnames(w.residual)
  list(
    top_perturbation = maxp,
    top_credible_set = first,
    full_assignment = assignment,
    top_lbf = top_lbf,
    full_lbf = full_lbf,
    full_signs = full_signs
  )
}

.Random.seed <- pc$rng_state_after_control_pca
started <- proc.time()[["elapsed"]]
pipeline_output <- classify_grouped_responses(
  w.residual = Y_pc,
  fingerprints = list(Lambdas = X, dists = all_dists),
  top = 100,
  mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
)
elapsed_seconds <- proc.time()[["elapsed"]] - started

result <- list(
  output = pipeline_output,
  response_names = colnames(Y_pc),
  method = "RNA Fingerprinting (full)",
  parameters = list(
    seed = 1448145,
    n_control_pcs = 30L,
    top = 100L,
    L = 10L,
    uncertainty_draws = 50L,
    group_level = TRUE
  ),
  validation = list(
    max_lambda_difference = max_lambda_difference,
    n_fingerprints = ncol(X),
    n_genes = nrow(X),
    n_responses = ncol(Y_pc)
  ),
  provenance = list(
    created = format(Sys.time(), tz = "UTC"),
    elapsed_seconds = elapsed_seconds,
    processed_input_sha256 = sha256_file(processed_path),
    pc_input_sha256 = sha256_file(pc_path),
    rna_fingerprinting_commit = observed_commit,
    package_versions = vapply(
      c("RNAFingerprinting", "susieR", "irlba", "pbmcapply", "gwps"),
      function(package) as.character(utils::packageVersion(package)),
      character(1)
    ),
    session_info = utils::capture.output(sessionInfo())
  )
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
saveRDS(result, output_path)
message("Saved full-pipeline results to ", normalizePath(output_path))
