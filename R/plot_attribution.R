#' Plot row-level attribution
#'
#' @description
#' Plots row-level attribution support fractions for a
#' \code{susieLMM_attribution} object.
#'
#' @param x A \code{susieLMM_attribution} object returned by
#' \code{attribute()}.
#' @param type Plot type. \code{"index"} draws one row-index support panel per
#' attribution target, \code{"rank"} draws cumulative support curves, and
#' \code{"heatmap"} draws the sparse heatmap used by earlier versions.
#' @param view Attribution view. \code{"credible_set"} shows one
#' posterior-weighted attribution target per effect or credible set.
#' \code{"variables"} shows one target per variable within each selected effect.
#' \code{"both"} shows both.
#' @param include_posterior_average Legacy shortcut for choosing \code{view}.
#' If supplied, \code{TRUE} maps to \code{"both"} and \code{FALSE} maps to
#' \code{"variables"}.
#' @param label Labels to use for attribution targets. \code{"variable"}
#' uses column names from \code{X} when available, \code{"beta"} uses plotmath
#' beta labels based on column indices, and \code{"effect_variable"} includes
#' both effect and variable.
#' @param max_cumulative_support Only draw rows up to this cumulative positive
#' support fraction within each attribution target. Set to \code{NULL} to draw
#' all positive support.
#' @param max_rows_per_target Maximum number of rows to draw for each
#' attribution target. Set to \code{NULL} to use only
#' \code{max_cumulative_support} and \code{min_support}.
#' @param min_support Values below this support fraction are drawn as zero.
#' @param scale Color scale. \code{"row"} scales each attribution target to its
#' own maximum, while \code{"global"} uses raw support fractions on one shared
#' scale.
#' @param col Color palette used for the plot.
#' @param label_top Number of top supporting rows to label in \code{"index"}
#' plots.
#' @param show_support_summary Whether to show the per-panel text describing how
#' many rows explain 50% and 80% of positive support in \code{"index"} plots.
#' @param main Plot title.
#' @param ... Additional arguments passed to the underlying base plotting
#' function.
#'
#' @return Invisibly, a list with the plotted data frame. For
#' \code{type = "heatmap"}, the support matrices are also returned.
#' @method plot susieLMM_attribution
#' @export
plot.susieLMM_attribution <- function(x, type = c("index", "rank", "heatmap"),
                                      view = c("credible_set", "variables",
                                               "both"),
                                      include_posterior_average = NULL,
                                      label = c("variable", "beta",
                                                "effect_variable"),
                                      max_cumulative_support = 0.8,
                                      max_rows_per_target = NULL,
                                      min_support = 0,
                                      scale = c("row", "global"),
                                      col = NULL,
                                      label_top = 0,
                                      show_support_summary = TRUE,
                                      main = "Row Attribution Support",
                                      ...) {
  type <- match.arg(type)
  view <- match.arg(view)
  label <- match.arg(label)
  scale <- match.arg(scale)
  if (!is.null(include_posterior_average)) {
    if (!is.logical(include_posterior_average) ||
        length(include_posterior_average) != 1 ||
        is.na(include_posterior_average)) {
      stop("include_posterior_average must be TRUE or FALSE.")
    }
    view <- if (isTRUE(include_posterior_average)) {
      "both"
    } else {
      "variables"
    }
  }
  if (!is.null(max_cumulative_support) &&
      (!is.numeric(max_cumulative_support) ||
       length(max_cumulative_support) != 1 ||
       is.na(max_cumulative_support) ||
       max_cumulative_support <= 0 ||
       max_cumulative_support > 1)) {
    stop("max_cumulative_support must be NULL or a numeric scalar in (0, 1].")
  }
  if (!is.numeric(min_support) || length(min_support) != 1 ||
      is.na(min_support) || min_support < 0) {
    stop("min_support must be a non-negative numeric scalar.")
  }
  if (!is.null(max_rows_per_target) &&
      (!is.numeric(max_rows_per_target) ||
       length(max_rows_per_target) != 1 ||
       is.na(max_rows_per_target) ||
       max_rows_per_target < 1)) {
    stop("max_rows_per_target must be NULL or a positive numeric scalar.")
  }
  if (!is.null(max_rows_per_target)) {
    max_rows_per_target <- as.integer(max_rows_per_target)
  }
  if (!is.numeric(label_top) || length(label_top) != 1 ||
      is.na(label_top) || label_top < 0) {
    stop("label_top must be a non-negative numeric scalar.")
  }
  label_top <- as.integer(label_top)
  if (!is.logical(show_support_summary) ||
      length(show_support_summary) != 1 ||
      is.na(show_support_summary)) {
    stop("show_support_summary must be TRUE or FALSE.")
  }
  plot_data <- .susieLMM_attribution_plot_data(
    x,
    view = view
  )
  if (type == "index") {
    return(.susieLMM_plot_attribution_index(
      plot_data,
      min_support = min_support,
      max_cumulative_support = max_cumulative_support,
      max_rows_per_target = max_rows_per_target,
      label = label,
      scale = scale,
      col = col,
      label_top = label_top,
      show_support_summary = show_support_summary,
      main = main,
      ...
    ))
  }
  if (type == "rank") {
    return(.susieLMM_plot_attribution_rank(
      plot_data,
      min_support = min_support,
      max_cumulative_support = max_cumulative_support,
      max_rows_per_target = max_rows_per_target,
      label = label,
      col = col,
      label_top = label_top,
      main = main,
      ...
    ))
  }
  mat_info <- .susieLMM_attribution_support_matrix(
    plot_data,
    min_support = min_support,
    max_cumulative_support = max_cumulative_support,
    max_rows_per_target = max_rows_per_target,
    label = label
  )
  support <- mat_info$support
  plot_support <- .susieLMM_scale_attribution_support(support, scale)

  if (is.null(col)) {
    col <- c("white", grDevices::hcl.colors(99, "YlOrRd"))
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  target_labels <- mat_info$labels
  y_cex <- min(1, max(0.45, 8 / length(mat_info$label_text)))
  left_margin <- max(4, min(16, max(nchar(mat_info$label_text)) * 0.42))
  graphics::par(mar = c(4.2, left_margin, 3.2, 1))

  y_order <- rev(seq_len(nrow(plot_support)))
  z <- t(plot_support[y_order, , drop = FALSE])
  zmax <- max(plot_support, na.rm = TRUE)
  if (!is.finite(zmax) || zmax <= 0) {
    zmax <- 1
  }
  zlim <- c(0, zmax)
  graphics::image(
    x = seq_len(ncol(support)),
    y = seq_len(nrow(support)),
    z = z,
    col = col,
    zlim = zlim,
    axes = FALSE,
    xlab = "Row index",
    ylab = "",
    main = main,
    useRaster = TRUE,
    ...
  )
  graphics::axis(1)
  graphics::axis(2, at = seq_len(nrow(support)),
                 labels = rev(target_labels), las = 2, cex.axis = y_cex)
  graphics::box()

  effect_order <- mat_info$effect[y_order]
  effect_breaks <- which(effect_order[-1] != effect_order[-length(effect_order)])
  if (length(effect_breaks) > 0) {
    graphics::abline(h = effect_breaks + 0.5, col = "grey60", lwd = 0.8)
  }

  invisible(list(data = plot_data, support = support,
                 plotted_support = plot_support))
}

.susieLMM_plot_attribution_index <- function(plot_data, min_support = 0,
                                             max_cumulative_support = 0.8,
                                             max_rows_per_target = NULL,
                                             label = "variable",
                                             scale = c("row", "global"),
                                             col = NULL,
                                             label_top = 0,
                                             show_support_summary = TRUE,
                                             main = "Row Attribution Support",
                                             ...) {
  scale <- match.arg(scale)
  n_rows <- max(plot_data$row_index, na.rm = TRUE)
  plot_data <- .susieLMM_filter_attribution_plot_data(
    plot_data,
    min_support = min_support,
    max_cumulative_support = max_cumulative_support,
    max_rows_per_target = max_rows_per_target
  )
  targets <- .susieLMM_attribution_targets(plot_data, label = label)
  target_data <- split(plot_data, plot_data$effect_id)
  target_data <- target_data[targets$effect_id]
  n_targets <- length(target_data)
  if (n_targets == 0) {
    stop("No positive support was found to plot.")
  }
  if (is.null(col)) {
    col <- rev(grDevices::hcl.colors(100, "Blues 3"))
  }
  global_ymax <- max(plot_data$plot_support_fraction, na.rm = TRUE)
  if (!is.finite(global_ymax) || global_ymax <= 0) {
    global_ymax <- 1
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mfrow = c(n_targets, 1), mar = c(0.9, 4.6, 2.6, 0.8),
                oma = c(3.0, 3.2, 2.6, 0.2))

  for (i in seq_along(target_data)) {
    block <- target_data[[i]]
    target_ymax <- max(block$plot_support_fraction, na.rm = TRUE)
    if (!is.finite(target_ymax) || target_ymax <= 0) {
      target_ymax <- 1
    }
    ymax <- if (scale == "global") global_ymax else target_ymax
    graphics::plot(
      NA,
      xlim = c(1, n_rows),
      ylim = c(0, ymax * 1.18),
      xaxs = "i",
      yaxs = "i",
      axes = FALSE,
      xlab = "",
      ylab = "",
      main = "",
      ...
    )
    graphics::axis(2, las = 1, cex.axis = 0.75)
    if (i == n_targets) {
      graphics::axis(1, cex.axis = 0.75)
    }
    graphics::box(col = "grey70")
    graphics::abline(h = 0, col = "grey85")

    colors <- .susieLMM_support_colors(
      block$plot_support_fraction,
      col = col,
      zmax = if (scale == "global") global_ymax else target_ymax
    )
    graphics::segments(
      x0 = block$row_index,
      y0 = 0,
      x1 = block$row_index,
      y1 = block$plot_support_fraction,
      col = colors,
      lwd = 1.1
    )

    top_block <- block[order(block$support_rank), , drop = FALSE]
    n_label <- min(label_top, nrow(top_block))
    if (n_label > 0) {
      top_block <- top_block[seq_len(n_label), , drop = FALSE]
      graphics::points(
        top_block$row_index,
        top_block$plot_support_fraction,
        pch = 19,
        cex = 0.65,
        col = "#b53d2a"
      )
      graphics::text(
        top_block$row_index,
        top_block$plot_support_fraction,
        labels = top_block$rowname,
        pos = 3,
        cex = 0.68,
        srt = 35,
        xpd = NA,
        col = "#3b302f"
      )
    }

    note <- if (isTRUE(show_support_summary)) {
      .susieLMM_attribution_panel_note(block)
    } else {
      ""
    }
    has_note <- nzchar(note)
    # Panel title: bold credible-set / variable label, with the support note as
    # a lighter second line beneath it. Keeping the label here (rather than on
    # the y-axis) avoids overflow when a credible set has many variables.
    graphics::mtext(targets$label_text[i], side = 3,
                    line = if (has_note) 1.15 else 0.35,
                    adj = 0, font = 2, cex = 0.85)
    if (has_note) {
      graphics::mtext(note, side = 3, line = 0.2, adj = 0, cex = 0.74,
                      col = "grey30")
    }
  }
  graphics::mtext(main, outer = TRUE, side = 3, line = 1, font = 2)
  graphics::mtext("Row index", outer = TRUE, side = 1, line = 2.2)
  graphics::mtext("Positive support fraction", outer = TRUE, side = 2,
                  line = 1.9)

  invisible(list(data = plot_data))
}

.susieLMM_plot_attribution_rank <- function(plot_data, min_support = 0,
                                            max_cumulative_support = 0.8,
                                            max_rows_per_target = NULL,
                                            label = "variable",
                                            col = NULL,
                                            label_top = 0,
                                            main = "Row Attribution Support",
                                            ...) {
  plot_data <- .susieLMM_filter_attribution_plot_data(
    plot_data,
    min_support = min_support,
    max_cumulative_support = max_cumulative_support,
    max_rows_per_target = max_rows_per_target
  )
  targets <- .susieLMM_attribution_targets(plot_data, label = label)
  target_data <- split(plot_data, plot_data$effect_id)
  target_data <- target_data[targets$effect_id]
  if (is.null(col)) {
    col <- grDevices::hcl.colors(length(target_data), "Dark 3")
  }
  if (length(col) < length(target_data)) {
    col <- rep(col, length.out = length(target_data))
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)
  graphics::par(mar = c(4.4, 4.5, 3.2, 1.2))
  xmax <- max(plot_data$support_rank, na.rm = TRUE)
  graphics::plot(
    NA,
    xlim = c(1, xmax),
    ylim = c(0, 1),
    xlab = "Supporting-row rank",
    ylab = "Cumulative positive support",
    main = main,
    log = "x",
    axes = FALSE,
    ...
  )
  graphics::axis(1)
  graphics::axis(2, las = 1)
  graphics::box()
  graphics::abline(h = c(0.5, 0.8), col = "grey80", lty = 2)
  for (i in seq_along(target_data)) {
    block <- target_data[[i]]
    graphics::lines(block$support_rank, block$cumulative_support,
                    col = col[i], lwd = 2)
    if (label_top > 0) {
      top_block <- block[seq_len(min(label_top, nrow(block))), ,
                         drop = FALSE]
      graphics::points(top_block$support_rank,
                       top_block$cumulative_support,
                       col = col[i], pch = 19, cex = 0.65)
    }
  }
  graphics::legend("bottomright", legend = targets$label_text, col = col,
                   lwd = 2, bty = "n", cex = 0.8)
  invisible(list(data = plot_data))
}

.susieLMM_attribution_plot_data <- function(x,
                                            view = c("credible_set",
                                                     "variables", "both")) {
  view <- match.arg(view)
  if (!inherits(x, "susieLMM_attribution")) {
    stop("x must be a susieLMM_attribution object.")
  }
  x_df <- as.data.frame(x)
  cs_labels <- .susieLMM_credible_set_labels(x_df)
  x_summary <- summary(x, top = nrow(x))
  rows <- lapply(x_summary, function(item) {
    if (identical(view, "credible_set") &&
        !identical(item$attribution_type, "posterior_average")) {
      return(NULL)
    }
    if (identical(view, "variables") &&
        identical(item$attribution_type, "posterior_average")) {
      return(NULL)
    }
    supporting <- item$top_supporting
    if (nrow(supporting) == 0 ||
        !("support_fraction" %in% names(supporting))) {
      return(NULL)
    }
    effect_id <- if (identical(item$attribution_type, "posterior_average")) {
      sprintf("Effect %d credible set", item$effect)
    } else {
      sprintf("Effect %d %s", item$effect, item$variable_name)
    }
    if (!is.na(item$direction_name)) {
      effect_id <- paste(effect_id, item$direction_name)
    }
    target_label <- if (identical(item$attribution_type,
                                  "posterior_average")) {
      .susieLMM_get_credible_set_label(cs_labels, item$effect,
                                       item$direction_name)
    } else {
      item$variable_name
    }
    data.frame(
      effect_id = effect_id,
      effect = item$effect,
      attribution_type = item$attribution_type,
      variable_index = item$variable_index,
      variable_name = item$variable_name,
      target_label = target_label,
      support_rank = seq_len(nrow(supporting)),
      rowname = supporting$gene,
      row_index = supporting$gene_index,
      support_fraction = supporting$support_fraction,
      cumulative_support = supporting$cumulative_support,
      row.names = NULL
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0 && identical(view, "credible_set")) {
    return(.susieLMM_aggregate_credible_set_plot_data(x_df, cs_labels))
  }
  if (length(rows) == 0) {
    stop("No positive support was found to plot.")
  }
  out <- do.call(rbind, rows)
  out <- out[!is.na(out$support_fraction), , drop = FALSE]
  if (nrow(out) == 0) {
    stop("No positive support was found to plot.")
  }
  rownames(out) <- NULL
  out
}

.susieLMM_aggregate_credible_set_plot_data <- function(x, cs_labels) {
  x <- x[x$attribution_type == "variable", , drop = FALSE]
  if (nrow(x) == 0) {
    stop("No positive support was found to plot.")
  }
  key_cols <- "effect"
  if ("direction_name" %in% names(x)) {
    key_cols <- c(key_cols, "direction_name")
  }
  key <- interaction(x[key_cols], drop = TRUE, lex.order = TRUE)
  blocks <- split(x, key)
  rows <- lapply(blocks, function(block) {
    block <- block[order(block$gene_index), , drop = FALSE]
    genes <- unique(block[c("gene_index", "gene")])
    signed <- stats::aggregate(
      block$alpha_lj * block$signed_contribution,
      by = list(gene_index = block$gene_index),
      FUN = sum
    )
    names(signed)[2] <- "signed_contribution"
    supporting <- merge(genes, signed, by = "gene_index", sort = FALSE)
    supporting$raw_contribution <- NA_real_
    supporting <- supporting[order(-supporting$signed_contribution),
                             c("gene", "gene_index", "signed_contribution",
                               "raw_contribution"),
                             drop = FALSE]
    supporting$rank_supporting <- seq_len(nrow(supporting))
    support <- .susieLMM_positive_support_summary(supporting)
    supporting <- support$table
    supporting <- supporting[!is.na(supporting$support_fraction), ,
                             drop = FALSE]
    if (nrow(supporting) == 0) {
      return(NULL)
    }

    effect <- unique(block$effect)
    direction_name <- if ("direction_name" %in% names(block)) {
      unique(block$direction_name)
    } else {
      NA_character_
    }
    direction_name <- direction_name[1]
    effect_id <- sprintf("Effect %d credible set", effect[1])
    if (!is.na(direction_name)) {
      effect_id <- paste(effect_id, direction_name)
    }
    data.frame(
      effect_id = effect_id,
      effect = effect[1],
      attribution_type = "credible_set",
      variable_index = NA_integer_,
      variable_name = NA_character_,
      target_label = .susieLMM_get_credible_set_label(
        cs_labels, effect[1], direction_name
      ),
      support_rank = seq_len(nrow(supporting)),
      rowname = supporting$gene,
      row_index = supporting$gene_index,
      support_fraction = supporting$support_fraction,
      cumulative_support = supporting$cumulative_support,
      row.names = NULL
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) {
    stop("No positive support was found to plot.")
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.susieLMM_filter_attribution_plot_data <- function(plot_data, min_support = 0,
                                                   max_cumulative_support = 0.8,
                                                   max_rows_per_target = NULL) {
  plot_data$plot_support_fraction <- plot_data$support_fraction
  if (!is.null(max_cumulative_support)) {
    previous_support <- plot_data$cumulative_support -
      plot_data$support_fraction
    keep <- plot_data$cumulative_support <= max_cumulative_support |
      previous_support < max_cumulative_support
    plot_data$plot_support_fraction[!keep] <- 0
  }
  if (!is.null(max_rows_per_target)) {
    plot_data$plot_support_fraction[
      plot_data$support_rank > max_rows_per_target
    ] <- 0
  }
  if (min_support > 0) {
    plot_data$plot_support_fraction[
      plot_data$plot_support_fraction < min_support
    ] <- 0
  }
  plot_data <- plot_data[plot_data$plot_support_fraction > 0, , drop = FALSE]
  if (nrow(plot_data) == 0) {
    stop("No positive support was found to plot.")
  }
  plot_data
}

.susieLMM_attribution_targets <- function(plot_data, label = "variable") {
  targets <- unique(plot_data[c("effect_id", "effect", "attribution_type",
                                "variable_index", "variable_name",
                                "target_label")])
  labels <- .susieLMM_attribution_target_labels(targets, label)
  targets$label_text <- labels$text
  targets
}

.susieLMM_attribution_support_matrix <- function(plot_data, min_support = 0,
                                                 max_cumulative_support = 0.8,
                                                 max_rows_per_target = NULL,
                                                 label = "variable") {
  if (!is.null(max_cumulative_support)) {
    previous_support <- plot_data$cumulative_support -
      plot_data$support_fraction
    keep <- plot_data$cumulative_support <= max_cumulative_support |
      previous_support < max_cumulative_support
    plot_data$support_fraction[!keep] <- 0
  }
  if (!is.null(max_rows_per_target)) {
    plot_data$support_fraction[
      plot_data$support_rank > max_rows_per_target
    ] <- 0
  }
  targets <- unique(plot_data[c("effect_id", "effect", "attribution_type",
                                "variable_index", "variable_name",
                                "target_label")])
  n_rows <- max(plot_data$row_index, na.rm = TRUE)
  support <- matrix(0, nrow = nrow(targets), ncol = n_rows)
  rownames(support) <- targets$effect_id
  colnames(support) <- as.character(seq_len(n_rows))

  target_index <- match(plot_data$effect_id, targets$effect_id)
  support[cbind(target_index, plot_data$row_index)] <-
    plot_data$support_fraction
  if (min_support > 0) {
    support[support < min_support] <- 0
  }

  labels <- .susieLMM_attribution_target_labels(targets, label)
  list(support = support, effect = targets$effect, labels = labels$labels,
       label_text = labels$text)
}

.susieLMM_support_colors <- function(x, col, zmax) {
  if (!is.finite(zmax) || zmax <= 0) {
    zmax <- 1
  }
  idx <- pmax(1, pmin(length(col), ceiling((x / zmax) * length(col))))
  col[idx]
}

.susieLMM_attribution_panel_note <- function(block) {
  all_block <- block[order(block$support_rank), , drop = FALSE]
  n50 <- all_block$support_rank[
    which(all_block$cumulative_support >= 0.5)[1]
  ]
  n80 <- all_block$support_rank[
    which(all_block$cumulative_support >= 0.8)[1]
  ]
  if (is.na(n50) || is.na(n80)) {
    return("")
  }
  sprintf("top %d rows: 50%% support; top %d rows: 80%% support", n50, n80)
}

.susieLMM_scale_attribution_support <- function(support,
                                                scale = c("row", "global")) {
  scale <- match.arg(scale)
  if (scale == "global") {
    return(support)
  }
  row_max <- apply(support, 1, max, na.rm = TRUE)
  row_max[!is.finite(row_max) | row_max <= 0] <- 1
  support / row_max
}

.susieLMM_attribution_target_labels <- function(targets, label = "variable") {
  if (label == "effect_variable") {
    text <- targets$effect_id
    return(list(labels = text, text = text))
  }

  is_average <- targets$attribution_type == "posterior_average"
  is_credible_set <- targets$attribution_type %in%
    c("posterior_average", "credible_set")
  if (label == "variable") {
    text <- ifelse(is_credible_set,
                   targets$target_label,
                   targets$variable_name)
    duplicated_text <- duplicated(text) | duplicated(text, fromLast = TRUE)
    text[duplicated_text] <- paste0(text[duplicated_text], " (L",
                                    targets$effect[duplicated_text], ")")
    return(list(labels = text, text = text))
  }

  text <- ifelse(is_credible_set,
                 paste0("CS[", targets$effect, "]"),
                 paste0("beta[", targets$variable_index, "]"))
  label_text <- ifelse(is_credible_set,
                       paste0("CS", targets$effect),
                       paste0("beta_", targets$variable_index))
  list(labels = parse(text = text), text = label_text)
}

.susieLMM_credible_set_labels <- function(x) {
  x <- x[x$attribution_type == "variable", , drop = FALSE]
  if (nrow(x) == 0) {
    return(data.frame(effect = integer(), direction_name = character(),
                      target_label = character()))
  }
  if (!("direction_name" %in% names(x))) {
    x$direction_name <- NA_character_
  }
  keys <- unique(x[c("effect", "direction_name")])
  labels <- vapply(seq_len(nrow(keys)), function(i) {
    block <- x[x$effect == keys$effect[i], , drop = FALSE]
    if (!is.na(keys$direction_name[i])) {
      block <- block[block$direction_name == keys$direction_name[i], ,
                     drop = FALSE]
    }
    variable_names <- unique(block$variable_name)
    variable_names <- variable_names[!is.na(variable_names)]
    .susieLMM_format_credible_set_label(keys$effect[i], variable_names)
  }, character(1))
  data.frame(effect = keys$effect, direction_name = keys$direction_name,
             target_label = labels, stringsAsFactors = FALSE)
}

.susieLMM_get_credible_set_label <- function(labels, effect,
                                             direction_name = NA_character_) {
  if (nrow(labels) == 0) {
    return(sprintf("CS%d", effect))
  }
  idx <- labels$effect == effect
  if ("direction_name" %in% names(labels)) {
    if (is.na(direction_name)) {
      idx <- idx & is.na(labels$direction_name)
    } else {
      idx <- idx & labels$direction_name == direction_name
    }
  }
  if (!any(idx)) {
    return(sprintf("CS%d", effect))
  }
  labels$target_label[which(idx)[1]]
}

.susieLMM_format_credible_set_label <- function(effect, variable_names,
                                                max_names = 3) {
  prefix <- sprintf("CS%d", effect)
  n_vars <- length(variable_names)
  if (n_vars == 0) {
    return(prefix)
  }
  if (n_vars <= max_names) {
    return(paste0(prefix, ": ", paste(variable_names, collapse = ", ")))
  }
  sprintf("%s: %d vars", prefix, n_vars)
}
