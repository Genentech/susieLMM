# Figure 3 generator and metrics preserved from commit 38c7977816ff4b3b0a0441e0e80bd98e24cb6cd0
# Only change to simulate_condition: expose the generated controls for PCA.
n <- 1000L
p <- 1000L
n_programs <- 100L
program_size <- 10L
n_target_programs <- 50L
n_nuisance_programs <- 50L
n_controls <- 1000L
n_causal <- 10L
L <- 20L
rho_target <- 0.7
rho_nuisance <- 0.8

program_rows <- function(program) {
  ((program - 1L) * program_size + 1L):(program * program_size)
}

add_exchangeable_programs <- function(profiles, programs, rho, selected) {
  if (length(selected) == 0L) return(profiles)
  for (program in programs) {
    rows <- program_rows(program)
    shared <- rnorm(length(selected))
    profiles[rows, selected] <-
      sqrt(rho) * matrix(
        shared,
        nrow = program_size,
        ncol = length(selected),
        byrow = TRUE
      ) +
      sqrt(1 - rho) * profiles[rows, selected, drop = FALSE]
  }
  profiles
}

draw_reference <- function(nuisance_aligned) {
  profiles <- matrix(rnorm(n * p), nrow = n, ncol = p)
  profiles <- add_exchangeable_programs(
    profiles,
    programs = seq_len(n_target_programs),
    rho = rho_target,
    selected = seq_len(p)
  )
  profiles <- add_exchangeable_programs(
    profiles,
    programs = (n_target_programs + 1L):n_programs,
    rho = rho_nuisance,
    selected = which(nuisance_aligned)
  )
  scale(profiles)
}

draw_query_profiles <- function(n_profiles) {
  profiles <- matrix(rnorm(n * n_profiles), nrow = n, ncol = n_profiles)
  add_exchangeable_programs(
    profiles,
    programs = (n_target_programs + 1L):n_programs,
    rho = rho_nuisance,
    selected = seq_len(n_profiles)
  )
}

make_query_sigma <- function() {
  Sigma <- diag(n)
  for (program in (n_target_programs + 1L):n_programs) {
    rows <- program_rows(program)
    Sigma[rows, rows] <- rho_nuisance
    diag(Sigma)[rows] <- 1
  }
  Sigma
}

kernel_cosine <- function(A, B) {
  sum(A * B) / sqrt(sum(A^2) * sum(B^2))
}

simulate_condition <- function() {
  set.seed(arguments$seed)

  nuisance_aligned <- rbinom(p, 1L, nuisance_probability) == 1L
  X <- draw_reference(nuisance_aligned)

  causal <- sample(seq_len(p), n_causal)
  beta <- numeric(p)
  beta[causal] <- sample(c(-1, 1), n_causal, replace = TRUE) *
    runif(n_causal, beta_range[[1]], beta_range[[2]])

  g_unit <- as.vector(draw_query_profiles(1L))
  epsilon <- rnorm(n, sd = sqrt(arguments$sigma_e2))
  y <- as.vector(
    X %*% beta + sqrt(arguments$sigma_g2) * g_unit + epsilon
  )

  controls <- t(draw_query_profiles(n_controls))
  Sigma_hat_raw <- corpcor::cor.shrink(controls, verbose = FALSE)
  shrinkage_intensity <- attr(Sigma_hat_raw, "lambda")
  if (is.null(shrinkage_intensity)) shrinkage_intensity <- NA_real_
  Sigma_hat <- as.matrix(Sigma_hat_raw)
  Sigma_hat <- (Sigma_hat + t(Sigma_hat)) / 2
  Sigma_query <- make_query_sigma()

  list(
    X = X,
    y = y,
    causal = causal,
    beta = beta,
    nuisance_aligned = which(nuisance_aligned),
    null_nuisance = setdiff(which(nuisance_aligned), causal),
    controls = controls,
    Sigma_hat = Sigma_hat,
    query_estimate_kernel_cosine = kernel_cosine(Sigma_query, Sigma_hat),
    empirical_design_query_kernel_cosine = kernel_cosine(
      tcrossprod(X) / p, Sigma_query
    ),
    shrinkage_intensity = shrinkage_intensity
  )
}


get_metrics <- function(model, causal, null_nuisance) {
  if (is.null(model)) {
    return(data.frame(
      total_cs = NA_integer_, correct_cs = NA_integer_,
      false_cs = NA_integer_, false_nuisance_cs = NA_integer_,
      missed_causal = NA_integer_, power = NA_real_, fdr = NA_real_,
      max_null_nuisance_pip = NA_real_, sum_null_nuisance_pip = NA_real_
    ))
  }
  cs <- model$sets$cs
  if (is.null(cs) || length(cs) == 0L) {
    total_cs <- correct_cs <- false_cs <- false_nuisance_cs <- 0L
    covered <- integer()
  } else {
    cs_has_causal <- vapply(
      cs, function(variables) any(variables %in% causal), logical(1)
    )
    cs_has_nuisance <- vapply(
      cs, function(variables) any(variables %in% null_nuisance), logical(1)
    )
    covered <- unique(unlist(cs, use.names = FALSE))
    total_cs <- length(cs)
    correct_cs <- sum(cs_has_causal)
    false_cs <- sum(!cs_has_causal)
    false_nuisance_cs <- sum(!cs_has_causal & cs_has_nuisance)
  }
  missed_causal <- sum(!(causal %in% covered))
  nuisance_pip <- if (
    is.null(model$pip) || length(null_nuisance) == 0L
  ) numeric() else model$pip[null_nuisance]
  data.frame(
    total_cs = total_cs,
    correct_cs = correct_cs,
    false_cs = false_cs,
    false_nuisance_cs = false_nuisance_cs,
    missed_causal = missed_causal,
    power = 1 - missed_causal / length(causal),
    fdr = if (total_cs == 0L) 0 else false_cs / total_cs,
    max_null_nuisance_pip = if (length(nuisance_pip) == 0L) 0 else
      max(nuisance_pip, na.rm = TRUE),
    sum_null_nuisance_pip = if (length(nuisance_pip) == 0L) 0 else
      sum(nuisance_pip, na.rm = TRUE)
  )
}

