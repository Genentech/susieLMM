#' Post-hoc gene-level attribution
#'
#' @description
#' Computes post-hoc row-level contributions for fitted susieLMM models
#' without refitting the model. This is an explanatory
#' diagnostic; it does not change PIPs or credible sets.
#'
#' @param fit A fitted model object.
#' @param ... Arguments passed to methods.
#'
#' @return A data frame of attribution results.
#' @export
attribute <- function(fit, ...) {
  UseMethod("attribute")
}

#' Post-hoc gene-level attribution for a susieLMM fit
#'
#' @description
#' Computes covariance-adjusted, gene-level contributions for selected SuSiE
#' effects and perturbations without refitting the model. This is a post-hoc
#' explanation of fitted scores; it does not change PIPs or credible sets.
#'
#' For effect \code{l} and perturbation \code{j}, the reported raw
#' contributions decompose the covariance-adjusted score
#' \code{t(x_j) \%*\% V^{-1} \%*\% r_l}, where
#' \code{V = sigma_g2 * Sigma + sigma2 * I}. Positive signed contributions
#' support the perturbation in the selected direction; negative signed
#' contributions argue against it. Because \code{V^{-1}} is used, these are
#' precision-adjusted evidence contributions rather than raw gene-wise
#' products.
#'
#' @param fit A \code{susieLMM} object.
#' @param X Original design matrix.
#' @param y Original response vector.
#' @param Sigma Row covariance matrix used in the fit.
#' @param effects Optional SuSiE effect indices.
#' @param variables Optional perturbation columns, as indices or names. If
#' omitted, credible set variables are used when available; otherwise the
#' largest posterior weights for each effect are used.
#' @param top Number of fallback variables per effect used when no credible set
#' is available. Also stored as the default \code{summary()} display size.
#' @param credible_sets_only Whether defaults should prefer credible-set effects
#' and variables when available.
#' @param posterior_average Whether to add effect-level posterior-averaged
#' attribution rows over each effect's selected variables.
#' @param ... Reserved for additional arguments.
#' @param include_opposing Whether to keep genes with negative signed
#' contributions. If \code{FALSE}, only non-negative signed contributions are
#' returned.
#'
#' @return A data frame of class \code{susieLMM_attribution}.
#' @export
attribute.susieLMM <- function(fit, X = NULL, y = NULL, Sigma = NULL,
                               effects = NULL, variables = NULL, top = 10,
                               credible_sets_only = TRUE,
                               posterior_average = TRUE,
                               include_opposing = TRUE, ...) {
  if (!inherits(fit, "susieLMM")) {
    stop("fit must be a susieLMM object.")
  }
  if (is.null(fit$model$alpha) || is.null(fit$model$mu)) {
    stop("fit$model must contain SuSiE alpha and mu matrices.")
  }
  if (!is.numeric(top) || length(top) != 1 || is.na(top) || top < 1) {
    stop("top must be a positive numeric scalar.")
  }
  top <- as.integer(top)

  data <- .attribute_susie_data(fit, X = X, y = y, Sigma = Sigma)
  X_scaled <- data$X
  y_centered <- data$y
  U <- data$U
  lambda <- data$lambda

  alpha <- fit$model$alpha
  mu <- fit$model$mu
  L <- nrow(alpha)
  p <- ncol(alpha)
  n <- nrow(X_scaled)

  if (ncol(X_scaled) != p || length(y_centered) != n) {
    stop("Supplied data dimensions do not match fit$model.")
  }

  col_names <- colnames(X_scaled)
  if (is.null(col_names)) {
    col_names <- as.character(seq_len(p))
  }
  row_names <- rownames(X_scaled)
  if (is.null(row_names)) {
    row_names <- as.character(seq_len(n))
  }

  cs_map <- .susieLMM_cs_map(fit$model)
  if (is.null(effects)) {
    effects <- .susieLMM_default_effects(alpha, fit$model, cs_map,
                                         credible_sets_only)
  } else {
    effects <- .susieLMM_match_effects(effects, L)
  }
  if (length(effects) == 0) {
    stop("No effects selected for attribution.")
  }

  variable_index <- .susieLMM_match_variables(variables, col_names, p)
  beta_by_effect <- alpha * mu
  d <- fit$sigma_g2 * lambda + fit$sigma2

  rows <- list()
  row_id <- 1L
  for (l in effects) {
    other_effects <- setdiff(seq_len(L), l)
    beta_without_l <- if (length(other_effects) == 0) {
      rep(0, p)
    } else {
      colSums(beta_by_effect[other_effects, , drop = FALSE])
    }
    r_l <- as.vector(y_centered - X_scaled %*% beta_without_l)
    Vinv_r <- .susieLMM_apply_Vinv(r_l, U, lambda, fit$sigma2,
                                   fit$sigma_g2, d = d)

    vars_l <- if (is.null(variable_index)) {
      .susieLMM_default_variables(l, alpha, cs_map, top, credible_sets_only)
    } else {
      variable_index
    }
    vars_l <- unique(vars_l)
    if (length(vars_l) == 0) {
      next
    }

    Vinv_X <- .susieLMM_apply_Vinv(X_scaled[, vars_l, drop = FALSE], U,
                                   lambda, fit$sigma2, fit$sigma_g2, d = d)
    if (is.null(dim(Vinv_X))) {
      Vinv_X <- matrix(Vinv_X, ncol = 1)
    }

    signed_for_average <- matrix(0, nrow = n, ncol = length(vars_l))
    scores <- numeric(length(vars_l))

    for (k in seq_along(vars_l)) {
      j <- vars_l[k]
      raw <- 0.5 * (X_scaled[, j] * Vinv_r + r_l * Vinv_X[, k])
      score <- sum(X_scaled[, j] * Vinv_r)
      signed <- sign(score) * raw
      scores[k] <- score
      signed_for_average[, k] <- signed

      rank_supporting <- rank(-signed, ties.method = "first")
      rank_opposing <- rank(signed, ties.method = "first")
      keep <- rep(TRUE, n)
      if (!isTRUE(include_opposing)) {
        keep <- signed >= 0
      }

      rows[[row_id]] <- data.frame(
        attribution_type = "variable",
        effect = unname(l),
        variable_index = unname(j),
        variable_name = unname(col_names[j]),
        alpha_lj = unname(alpha[l, j]),
        mu_lj = unname(mu[l, j]),
        score_s_lj = unname(score),
        signed_score = unname(sign(score) * score),
        gene = row_names,
        gene_index = seq_len(n),
        raw_contribution = unname(raw),
        signed_contribution = unname(signed),
        rank_supporting = unname(rank_supporting),
        rank_opposing = unname(rank_opposing),
        row.names = NULL,
        stringsAsFactors = FALSE
      )[keep, , drop = FALSE]
      row_id <- row_id + 1L
    }

    if (isTRUE(posterior_average)) {
      weights <- alpha[l, vars_l]
      avg_signed <- as.vector(signed_for_average %*% weights)
      rank_supporting <- rank(-avg_signed, ties.method = "first")
      rank_opposing <- rank(avg_signed, ties.method = "first")
      keep <- rep(TRUE, n)
      if (!isTRUE(include_opposing)) {
        keep <- avg_signed >= 0
      }
      rows[[row_id]] <- data.frame(
        attribution_type = "posterior_average",
        effect = unname(l),
        variable_index = NA_integer_,
        variable_name = NA_character_,
        alpha_lj = unname(sum(alpha[l, vars_l])),
        mu_lj = NA_real_,
        score_s_lj = unname(sum(weights * abs(scores))),
        signed_score = unname(sum(weights * abs(scores))),
        gene = row_names,
        gene_index = seq_len(n),
        raw_contribution = NA_real_,
        signed_contribution = unname(avg_signed),
        rank_supporting = unname(rank_supporting),
        rank_opposing = unname(rank_opposing),
        row.names = NULL,
        stringsAsFactors = FALSE
      )[keep, , drop = FALSE]
      row_id <- row_id + 1L
    }
  }

  ans <- if (length(rows) == 0) {
    data.frame(
      attribution_type = character(),
      effect = integer(),
      variable_index = integer(),
      variable_name = character(),
      alpha_lj = numeric(),
      mu_lj = numeric(),
      score_s_lj = numeric(),
      signed_score = numeric(),
      gene = character(),
      gene_index = integer(),
      raw_contribution = numeric(),
      signed_contribution = numeric(),
      rank_supporting = numeric(),
      rank_opposing = numeric(),
      stringsAsFactors = FALSE
    )
  } else {
    do.call(rbind, rows)
  }
  rownames(ans) <- NULL
  attr(ans, "top") <- top
  attr(ans, "call") <- match.call()
  class(ans) <- c("susieLMM_attribution", "data.frame")
  ans
}

#' @export
summary.susieLMM_attribution <- function(object, top = attr(object, "top"),
                                         ...) {
  if (is.null(top) || is.na(top)) {
    top <- 10
  }
  top <- as.integer(top)
  x <- as.data.frame(object)
  key_cols <- c("attribution_type", "effect", "variable_index",
                "variable_name", "score_s_lj", "alpha_lj")
  if ("direction_name" %in% names(x)) {
    key_cols <- c(key_cols, "direction_name")
  }
  keys <- unique(x[key_cols])
  out <- vector("list", nrow(keys))

  for (i in seq_len(nrow(keys))) {
    key <- keys[i, , drop = FALSE]
    idx <- x$attribution_type == key$attribution_type &
      x$effect == key$effect
    if (is.na(key$variable_index)) {
      idx <- idx & is.na(x$variable_index)
    } else {
      idx <- idx & x$variable_index == key$variable_index
    }
    if ("direction_name" %in% names(keys)) {
      idx <- idx & x$direction_name == key$direction_name
    }
    block <- x[idx, , drop = FALSE]
    supporting <- block[order(block$rank_supporting),
                        c("gene", "gene_index", "signed_contribution",
                          "raw_contribution", "rank_supporting"),
                        drop = FALSE]
    support <- .susieLMM_positive_support_summary(supporting)
    supporting <- support$table
    opposing <- block[order(block$rank_opposing),
                      c("gene", "gene_index", "signed_contribution",
                        "raw_contribution", "rank_opposing"),
                      drop = FALSE]
    out[[i]] <- list(
      attribution_type = key$attribution_type,
      effect = key$effect,
      variable_index = key$variable_index,
      variable_name = key$variable_name,
      score = key$score_s_lj,
      alpha = key$alpha_lj,
      direction_name = if ("direction_name" %in% names(key)) {
        key$direction_name
      } else {
        NA_character_
      },
      positive_support_total = support$total,
      n_genes_50 = support$n_genes_50,
      n_genes_80 = support$n_genes_80,
      top_supporting = head(supporting, top),
      top_opposing = head(opposing, top)
    )
  }
  class(out) <- "summary.susieLMM_attribution"
  out
}

#' @export
print.summary.susieLMM_attribution <- function(x, ...) {
  cat("\nSummary of susieLMM Attribution\n")
  cat("================================\n")
  for (item in x) {
    if (identical(item$attribution_type, "posterior_average")) {
      cat(sprintf("\nEffect %d posterior average", item$effect))
      cat(sprintf(" | posterior mass: %.4g", item$alpha))
      cat(sprintf(" | average signed score: %.4g\n", item$score))
    } else {
      cat(sprintf("\nEffect %d, variable %s [%d]",
                  item$effect, item$variable_name, item$variable_index))
      cat(sprintf(" | alpha: %.4g", item$alpha))
      cat(sprintf(" | score: %.4g\n", item$score))
    }
    if (!is.na(item$direction_name)) {
      cat(sprintf("Direction: %s\n", item$direction_name))
    }
    cat(.susieLMM_support_sentence(item), "\n", sep = "")
    cat("Top supporting genes:\n")
    display_cols <- c("gene", "gene_index", "support_fraction",
                      "cumulative_support")
    display_cols <- intersect(display_cols, names(item$top_supporting))
    top_supporting <- item$top_supporting[, display_cols, drop = FALSE]
    names(top_supporting)[names(top_supporting) == "gene"] <- "rowname"
    names(top_supporting)[names(top_supporting) == "gene_index"] <- "row_index"
    print(top_supporting, row.names = FALSE, ...)
  }
  invisible(x)
}

.susieLMM_positive_support_summary <- function(supporting,
                                               thresholds = c(0.5, 0.8)) {
  positive <- pmax(supporting$signed_contribution, 0)
  total <- sum(positive)
  if (total > 0) {
    supporting$positive_support <- positive
    supporting$support_fraction <- positive / total
    supporting$cumulative_support <- cumsum(supporting$support_fraction)
    n_genes <- vapply(thresholds, function(threshold) {
      which(supporting$cumulative_support >= threshold)[1]
    }, integer(1))
  } else {
    supporting$positive_support <- positive
    supporting$support_fraction <- NA_real_
    supporting$cumulative_support <- NA_real_
    n_genes <- rep(NA_integer_, length(thresholds))
  }
  list(
    table = supporting,
    total = total,
    n_genes_50 = unname(n_genes[1]),
    n_genes_80 = unname(n_genes[2])
  )
}

.susieLMM_support_sentence <- function(item) {
  if (!is.finite(item$positive_support_total) ||
      item$positive_support_total <= 0 ||
      is.na(item$n_genes_50) ||
      is.na(item$n_genes_80)) {
    return("No positive support was found for this attribution target.")
  }
  sprintf(
    "Top %d genes explain >50%% of positive support; top %d genes explain >80%%.",
    item$n_genes_50,
    item$n_genes_80
  )
}

.attribute_susie_data <- function(fit, X = NULL, y = NULL, Sigma = NULL) {
  if (is.null(X) || is.null(y) || is.null(Sigma)) {
    stop("X, y, and Sigma must be provided for attribution.")
  }
  if (nrow(X) != length(y) || nrow(X) != nrow(Sigma) ||
      nrow(Sigma) != ncol(Sigma)) {
    stop("Dimension of X, y, Sigma must match.")
  }

  X_scaled <- scale(X, center = fit$X_center, scale = fit$X_scale)
  y_centered <- as.numeric(y) - fit$y_mean
  eig <- eigen(Sigma, symmetric = TRUE)
  lambda <- pmax(eig$values, 0)
  list(
    X = X_scaled,
    y = y_centered,
    U = eig$vectors,
    lambda = lambda,
    row_names = rownames(X_scaled),
    col_names = colnames(X_scaled)
  )
}

.susieLMM_apply_Vinv <- function(v, U, lambda, sigma2, sigma_g2, d = NULL) {
  was_vector <- is.null(dim(v))
  if (was_vector) {
    v_names <- names(v)
    v <- matrix(v, ncol = 1)
  } else {
    v_names <- rownames(v)
  }
  if (is.null(d)) {
    d <- sigma_g2 * lambda + sigma2
  }
  if (any(d <= 0)) {
    stop("The diagonalized covariance contains non-positive entries.")
  }
  rotated <- t(U) %*% v
  solved <- U %*% (rotated / d)
  rownames(solved) <- v_names
  if (was_vector) {
    solved <- as.vector(solved)
    names(solved) <- v_names
  }
  solved
}

.susieLMM_cs_map <- function(model) {
  cs <- model$sets$cs
  if (is.null(cs) || length(cs) == 0) {
    return(list())
  }

  effect_index <- model$sets$cs_index
  if (is.null(effect_index) || length(effect_index) != length(cs)) {
    nm <- names(cs)
    effect_index <- suppressWarnings(as.integer(sub("^L", "", nm)))
    if (any(is.na(effect_index))) {
      effect_index <- seq_along(cs)
    }
  }

  ans <- vector("list", max(effect_index))
  for (i in seq_along(cs)) {
    ans[[effect_index[i]]] <- cs[[i]]
  }
  ans
}

.susieLMM_default_effects <- function(alpha, model, cs_map,
                                      credible_sets_only) {
  if (isTRUE(credible_sets_only) && length(cs_map) > 0) {
    return(which(vapply(cs_map, length, integer(1)) > 0))
  }
  if (!is.null(model$V) && length(model$V) == nrow(alpha)) {
    effects <- which(model$V > 1e-12)
    if (length(effects) > 0) {
      return(effects)
    }
  }
  max_alpha <- apply(alpha, 1, max)
  effects <- which(max_alpha > max(1e-4, 1 / ncol(alpha)))
  if (length(effects) == 0) {
    effects <- seq_len(nrow(alpha))
  }
  effects
}

.susieLMM_default_variables <- function(effect, alpha, cs_map, top,
                                        credible_sets_only) {
  if (isTRUE(credible_sets_only) && length(cs_map) >= effect &&
      length(cs_map[[effect]]) > 0) {
    return(cs_map[[effect]])
  }
  order(alpha[effect, ], decreasing = TRUE)[seq_len(min(top, ncol(alpha)))]
}

.susieLMM_match_effects <- function(effects, L) {
  if (is.character(effects)) {
    effects <- suppressWarnings(as.integer(sub("^L", "", effects)))
  }
  if (any(is.na(effects)) || any(effects < 1) || any(effects > L)) {
    stop("effects must be valid SuSiE effect indices.")
  }
  as.integer(effects)
}

.susieLMM_match_variables <- function(variables, col_names, p) {
  if (is.null(variables)) {
    return(NULL)
  }
  if (is.character(variables)) {
    matched <- match(variables, col_names)
    if (any(is.na(matched))) {
      stop("variables contains names not found in the fit or supplied X.")
    }
    return(as.integer(matched))
  }
  if (any(is.na(variables)) || any(variables < 1) || any(variables > p)) {
    stop("variables must be valid column indices or names.")
  }
  as.integer(variables)
}
