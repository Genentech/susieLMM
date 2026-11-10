analysis_base <- "inst/manuscript/real_data_examples/covariance_validation"

env_character <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) default else value
}

env_integer <- function(name, default) {
  value <- suppressWarnings(as.integer(env_character(name, as.character(default))))
  if (is.na(value)) stop("Environment variable ", name, " must be an integer")
  value
}

analysis_paths <- function() {
  run_tag <- env_character("SIGMA_RUN_TAG", "replogle_gwps_glmgampoi")
  root <- file.path(analysis_base, "results", run_tag)
  paths <- list(
    run_tag = run_tag,
    root = root,
    chunks = file.path(root, "de_chunks"),
    prepared = file.path(root, "prepared.rds")
  )
  dir.create(paths$root, recursive = TRUE, showWarnings = FALSE)
  dir.create(paths$chunks, recursive = TRUE, showWarnings = FALSE)
  paths
}

full_rank_model_matrix <- function(formula, data) {
  matrix <- stats::model.matrix(formula, data = data)
  decomposition <- qr(matrix)
  if (decomposition$rank < ncol(matrix)) {
    keep <- sort(decomposition$pivot[seq_len(decomposition$rank)])
    matrix <- matrix[, keep, drop = FALSE]
  }
  matrix
}

balanced_labels <- function(stratum, seed) {
  set.seed(seed)
  labels <- logical(length(stratum))
  groups <- split(seq_along(stratum), stratum, drop = TRUE)
  for (indices in groups) {
    indices <- sample(indices)
    labels[indices[seq_len(floor(length(indices) / 2))]] <- TRUE
  }
  labels
}

assign_crossfit_folds <- function(stratum, seed) {
  set.seed(seed)
  folds <- integer(length(stratum))
  groups <- split(seq_along(stratum), stratum, drop = TRUE)
  for (indices in groups) {
    indices <- sample(indices)
    folds[indices] <- rep(1:2, length.out = length(indices))
  }
  folds
}

center_within_strata <- function(values, stratum) {
  groups <- split(seq_along(stratum), stratum, drop = TRUE)
  for (indices in groups) {
    means <- rowMeans(values[, indices, drop = FALSE])
    values[, indices] <- values[, indices, drop = FALSE] - means
  }
  values
}

write_session_info <- function(path) {
  sink(path)
  on.exit(sink(), add = TRUE)
  print(sessionInfo())
}
