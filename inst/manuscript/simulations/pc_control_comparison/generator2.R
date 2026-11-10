# Generator preserved from 38c7977816ff4b3b0a0441e0e80bd98e24cb6cd0 (figure2/worker.R); original defaults.
n <- 1000L
p <- 1000L
n_causal <- 10L
n_blocks <- 100L
block_size <- 10L
rho <- 0.7
beta_mode <- "normal"
beta_sd <- 1
er_min_eigenvalue <- 0.01
make_base_block <- function(type, size) {
  if (type == "Identity") {
    return(diag(size))
  }
  if (type == "Block") {
    block <- matrix(rho, size, size)
    diag(block) <- 1
    return(block)
  }
  if (type == "ER") {
    block <- matrix(0, size, size)
    edge <- which(upper.tri(block), arr.ind = TRUE)
    present <- rbinom(nrow(edge), size = 1, prob = 0.9) == 1
    # Give each node a sign and derive edge signs from the node pair. This
    # retains positive and negative correlations but creates a coherent
    # within-program direction; independent edge signs cancel that direction
    # and make ten-gene ER blocks behave almost like Identity after the
    # positive-definite shift and correlation rescaling below.
    node_sign <- sample(c(-1, 1), size, replace = TRUE)
    weights <- runif(nrow(edge), 0.3, 0.9) *
      node_sign[edge[, 1L]] * node_sign[edge[, 2L]]
    block[edge[present, , drop = FALSE]] <- weights[present]
    block <- block + t(block)
    diag(block) <- 1
    lambda_min <- min(eigen(block, symmetric = TRUE, only.values = TRUE)$values)
    block <- block + max(0, er_min_eigenvalue - lambda_min) * diag(size)
    return(cov2cor(block))
  }
  if (type == "AR1") {
    adjacent_rho <- rbeta(size - 1L, 3, 1)
    block <- diag(size)
    for (i in 2:size) {
      for (j in seq_len(i - 1L)) {
        block[i, j] <- block[j, i] <- prod(adjacent_rho[j:(i - 1L)])
      }
    }
    return(block)
  }
  stop("Unknown covariance architecture: ", type)
}

transform_independent_rows <- function(white, blocks) {
  transformed <- white
  first <- 1L
  for (block in blocks) {
    last <- first + nrow(block) - 1L
    index <- first:last
    transformed[index, ] <- t(chol(block)) %*% white[index, , drop = FALSE]
    first <- last + 1L
  }
  transformed
}

draw_beta <- function(causal) {
  beta <- numeric(p)
  if (beta_mode == "normal") {
    beta[causal] <- rnorm(length(causal), sd = beta_sd)
  } else {
    beta[causal] <- sample(c(-1, 1), length(causal), replace = TRUE) *
      runif(length(causal), 0.5, 1)
  }
  beta
}

simulate_architecture <- function(arch, seed) {
  set.seed(seed)
  row_block <- rep(seq_len(n_blocks), each = block_size)

  # Keep this branch synchronized with Figure 1 through the generation of the
  # unit-scale random effect. Figure 2 is therefore a repeated extension of
  # the illustrative block example rather than a separately tuned simulation.
  if (arch == "Block") {
    block_component <- matrix(rnorm(n_blocks * p), n_blocks, p)
    individual_component <- matrix(rnorm(n * p), n, p)
    X <- sqrt(rho) * block_component[row_block, , drop = FALSE] +
      sqrt(1 - rho) * individual_component
    X <- scale(X)

    causal <- sample(seq_len(p), n_causal)
    beta <- draw_beta(causal)

    g_unit <- sqrt(rho) * rnorm(n_blocks)[row_block] +
      sqrt(1 - rho) * rnorm(n)
    epsilon_unit <- rnorm(n)
    Sigma <- outer(row_block, row_block, "==") * rho
    diag(Sigma) <- 1
  } else {
    blocks <- lapply(seq_len(n_blocks), function(i) {
      make_base_block(arch, block_size)
    })
    Sigma <- as.matrix(Matrix::bdiag(blocks))
    X <- transform_independent_rows(matrix(rnorm(n * p), n, p), blocks)
    X <- scale(X)

    causal <- sample(seq_len(p), n_causal)
    beta <- draw_beta(causal)

    g_unit <- as.vector(
      transform_independent_rows(matrix(rnorm(n), n, 1L), blocks)
    )
    epsilon_unit <- rnorm(n)
  }

  list(
    X = X,
    beta = beta,
    causal = causal,
    g_unit = g_unit,
    epsilon_unit = epsilon_unit,
    Sigma = Sigma
  )
}

credible_set_metrics <- function(fit, causal) {
  sets <- fit$sets$cs
  if (is.null(sets) || length(sets) == 0L) {
    return(c(total_cs = 0, false_cs = 0, power = 0, fdr = 0))
  }
  false <- sum(!vapply(sets, function(set) any(set %in% causal), logical(1)))
  covered <- intersect(unique(unlist(sets, use.names = FALSE)), causal)
  c(
    total_cs = length(sets),
    false_cs = false,
    power = length(covered) / length(causal),
    fdr = false / length(sets)
  )
}

