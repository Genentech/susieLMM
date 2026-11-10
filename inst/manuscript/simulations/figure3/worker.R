suppressPackageStartupMessages(library(corpcor))
suppressPackageStartupMessages(library(susieR))

parse_arguments <- function(arguments) {
  values <- list(
    seed = 1L,
    effect_profile = "weak",
    sigma_g2 = 1,
    sigma_e2 = 1,
    output_dir = file.path(
      "inst", "manuscript", "simulations", "results",
      "figure3", "p005"
    ),
    overwrite = FALSE
  )
  aliases <- c(
    "effect-profile" = "effect_profile",
    "sigma-g2" = "sigma_g2",
    "sigma-e2" = "sigma_e2",
    "output-dir" = "output_dir"
  )
  for (argument in arguments) {
    if (!grepl("^--[^=]+=.+$", argument)) {
      stop("Arguments must use --name=value syntax; received: ", argument)
    }
    pieces <- strsplit(sub("^--", "", argument), "=", fixed = TRUE)[[1]]
    name <- pieces[[1]]
    value <- paste(pieces[-1], collapse = "=")
    if (name %in% names(aliases)) name <- unname(aliases[[name]])
    if (!name %in% names(values)) stop("Unknown argument: --", pieces[[1]])
    values[[name]] <- value
  }
  values$seed <- as.integer(values$seed)
  values$sigma_g2 <- as.numeric(values$sigma_g2)
  values$sigma_e2 <- as.numeric(values$sigma_e2)
  values$overwrite <- tolower(as.character(values$overwrite)) %in%
    c("1", "true", "yes")
  values
}

number_tag <- function(x) {
  gsub("-", "m", gsub("[.]", "p", format(x, scientific = FALSE, trim = TRUE)))
}

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1) stop("Could not determine worker path.")
script_file <- normalizePath(sub("^--file=", "", script_argument))
repo_root <- normalizePath(file.path(dirname(script_file), "..", "..", "..", ".."))
setwd(repo_root)

if (requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
} else {
  suppressPackageStartupMessages(library(susieLMM))
}

arguments <- parse_arguments(commandArgs(trailingOnly = TRUE))
stopifnot(
  arguments$seed >= 1L,
  arguments$effect_profile %in% c("weak", "moderate"),
  arguments$sigma_g2 %in% c(0.01, 0.1, 1, 4, 10, 100),
  arguments$sigma_e2 > 0
)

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
nuisance_probability <- as.numeric(Sys.getenv(
  "FIG3_NUISANCE_PROBABILITY", "0.05"
))
effect_ranges <- list(weak = c(0.20, 0.50), moderate = c(0.40, 0.70))
beta_range <- effect_ranges[[arguments$effect_profile]]

stopifnot(
  n_programs * program_size == n,
  n_target_programs + n_nuisance_programs == n_programs,
  nuisance_probability > 0,
  nuisance_probability < 1
)

dir.create(arguments$output_dir, recursive = TRUE, showWarnings = FALSE)
output_file <- file.path(
  arguments$output_dir,
  sprintf(
    "unified_program_seed%03d_%s_sg%s.csv",
    arguments$seed,
    arguments$effect_profile,
    number_tag(arguments$sigma_g2)
  )
)
if (file.exists(output_file) && !arguments$overwrite) {
  message("Output already exists; skipping: ", output_file)
  quit(save = "no", status = 0)
}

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
    Sigma_hat = Sigma_hat,
    query_estimate_kernel_cosine = kernel_cosine(Sigma_query, Sigma_hat),
    empirical_design_query_kernel_cosine = kernel_cosine(
      tcrossprod(X) / p, Sigma_query
    ),
    shrinkage_intensity = shrinkage_intensity
  )
}

run_fit <- function(key, label, fit_function, diagnostics) {
  message("Fitting ", label)
  warning_messages <- character()
  error_message <- ""
  started <- proc.time()[["elapsed"]]
  value <- tryCatch(
    withCallingHandlers(
      fit_function(),
      warning = function(warning_condition) {
        warning_messages <<- c(
          warning_messages, conditionMessage(warning_condition)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error_condition) {
      error_message <<- conditionMessage(error_condition)
      NULL
    }
  )
  diagnostics[[key]] <- list(
    elapsed_seconds = proc.time()[["elapsed"]] - started,
    warnings = unique(warning_messages),
    error = error_message
  )
  list(value = value, diagnostics = diagnostics)
}

fit_models <- function(sim) {
  X <- sim$X
  y <- sim$y
  diagnostics <- list()
  fits <- list()
  specifications <- list(
    susie = list(
      "ordinary SuSiE",
      function() susieR::susie(
        X, y, L = L, max_iter = 500, verbose = FALSE
      )
    ),
    inf_mom = list(
      "SuSiE-inf (default MoM)",
      function() susieR::susie(
        X, y,
        L = L,
        unmappable_effects = "inf",
        estimate_residual_method = "MoM",
        max_iter = 500,
        verbose = FALSE
      )
    ),
    ash = list(
      "SuSiE-ash",
      function() susieR::susie(
        X, y,
        L = L,
        unmappable_effects = "ash",
        slot_prior = susieR::slot_prior_betabinom(1, 1),
        max_iter = 500,
        verbose = FALSE
      )
    ),
    lmm_query = list(
      "susieLMM with query-control covariance",
      function() susieLMM(
        X, y, sim$Sigma_hat,
        L = L,
        final_max_iter = 500,
        diagnostics = FALSE,
        verbose = FALSE
      )
    )
  )

  for (key in names(specifications)) {
    result <- run_fit(
      key,
      specifications[[key]][[1]],
      specifications[[key]][[2]],
      diagnostics
    )
    fits[[key]] <- result$value
    diagnostics <- result$diagnostics
  }
  attr(fits, "diagnostics") <- diagnostics
  fits
}

get_model <- function(fit_key, fit) {
  if (fit_key == "lmm_query" && !is.null(fit)) fit$model else fit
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

get_converged <- function(fit) {
  if (is.null(fit)) return(NA)
  if (!is.null(fit$converged)) return(isTRUE(fit$converged))
  if (!is.null(fit$model$converged)) return(isTRUE(fit$model$converged))
  NA
}

get_variances <- function(fit_key, fit, model) {
  sigma2 <- sigma_g2 <- tau2 <- NA_real_
  if (!is.null(fit) && fit_key == "lmm_query") {
    sigma2 <- fit$sigma2
    sigma_g2 <- fit$sigma_g2
  } else if (!is.null(model)) {
    if (!is.null(model$sigma2)) sigma2 <- model$sigma2
    if (!is.null(model$tau2)) tau2 <- model$tau2
  }
  data.frame(
    fitted_sigma2 = sigma2,
    fitted_sigma_g2 = sigma_g2,
    fitted_tau2 = tau2,
    fitted_design_kernel_variance = if (is.na(tau2)) NA_real_ else p * tau2
  )
}

summarize_fits <- function(fits, sim) {
  labels <- data.frame(
    fit_key = c("susie", "inf_mom", "ash", "lmm_query"),
    method = c(
      "SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash",
      "susieLMM (query controls)"
    ),
    fitted_kernel = c(
      "I", "XX'/p (implicit)", "adaptive dense effects on X",
      "query-control covariance"
    ),
    stringsAsFactors = FALSE
  )
  diagnostics <- attr(fits, "diagnostics")
  rows <- lapply(seq_len(nrow(labels)), function(index) {
    fit_key <- labels$fit_key[[index]]
    fit <- fits[[fit_key]]
    model <- get_model(fit_key, fit)
    diagnostic <- diagnostics[[fit_key]]
    cbind(
      labels[index, , drop = FALSE],
      get_metrics(model, sim$causal, sim$null_nuisance),
      get_variances(fit_key, fit, model),
      data.frame(
        converged = get_converged(fit),
        elapsed_seconds = diagnostic$elapsed_seconds,
        warning_count = length(diagnostic$warnings),
        warnings = paste(diagnostic$warnings, collapse = " | "),
        error = diagnostic$error,
        stringsAsFactors = FALSE
      )
    )
  })
  do.call(rbind, rows)
}

message(
  "Simulating seed ", arguments$seed,
  ", effects = ", arguments$effect_profile,
  ", sigma_g2 = ", arguments$sigma_g2
)
sim <- simulate_condition()
fits <- fit_models(sim)
results <- summarize_fits(fits, sim)

metadata <- data.frame(
  simulation = "unified_random_nuisance_programs",
  seed = arguments$seed,
  effect_profile = arguments$effect_profile,
  beta_min = beta_range[[1]],
  beta_max = beta_range[[2]],
  sigma_g2 = arguments$sigma_g2,
  sigma_e2 = arguments$sigma_e2,
  structured_residual_fraction = arguments$sigma_g2 /
    (arguments$sigma_g2 + arguments$sigma_e2),
  n = n,
  p = p,
  n_programs = n_programs,
  program_size = program_size,
  n_target_programs = n_target_programs,
  n_nuisance_programs = n_nuisance_programs,
  rho_target = rho_target,
  rho_nuisance = rho_nuisance,
  nuisance_probability = nuisance_probability,
  n_nuisance_aligned = length(sim$nuisance_aligned),
  n_null_nuisance = length(sim$null_nuisance),
  n_causal_nuisance = sum(sim$causal %in% sim$nuisance_aligned),
  n_controls = n_controls,
  n_causal = n_causal,
  L = L,
  query_estimate_kernel_cosine = sim$query_estimate_kernel_cosine,
  empirical_design_query_kernel_cosine =
    sim$empirical_design_query_kernel_cosine,
  shrinkage_intensity = sim$shrinkage_intensity,
  susieR_version = as.character(packageVersion("susieR")),
  susieLMM_version = as.character(packageVersion("susieLMM")),
  stringsAsFactors = FALSE
)
results <- cbind(metadata[rep(1L, nrow(results)), , drop = FALSE], results)

temporary_file <- tempfile(
  pattern = paste0(basename(output_file), "."),
  tmpdir = dirname(output_file)
)
write.csv(results, temporary_file, row.names = FALSE)
if (!file.rename(temporary_file, output_file)) {
  unlink(temporary_file)
  stop("Could not atomically move result into place: ", output_file)
}
message("Wrote ", output_file)
