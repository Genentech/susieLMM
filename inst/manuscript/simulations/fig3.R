#!/usr/bin/env Rscript

# Reproduce manuscript Figure 3 from the completed 100-replicate benchmark.

suppressPackageStartupMessages(library(ggplot2))

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
simulation_dir <- dirname(script_file)
repo_root <- normalizePath(file.path(simulation_dir, "..", "..", ".."))
if (!file.exists(file.path(repo_root, "DESCRIPTION"))) {
  stop("Could not locate the susieLMM package root.")
}

summary_file <- file.path(simulation_dir, "figure3", "summary.csv")
if (!file.exists(summary_file)) {
  stop("Figure 3 summary data are missing: ", summary_file)
}
results <- read.csv(summary_file, stringsAsFactors = FALSE, check.names = FALSE)

required_columns <- c(
  "nuisance_probability", "effect_profile", "sigma_g2", "method",
  "mean_power", "sd_power", "mean_fdr", "sd_fdr"
)
if (!all(required_columns %in% names(results))) {
  stop("Figure 3 summary data do not contain the required columns.")
}

methods <- c(
  "SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash",
  "susieLMM (query controls)"
)
sigma_grid <- c(0.1, 1, 4, 10)
expected_grid <- expand.grid(
  nuisance_probability = c(0.05, 0.10),
  effect_profile = c("weak", "moderate"),
  sigma_g2 = sigma_grid,
  method = methods,
  stringsAsFactors = FALSE
)
grid_key <- function(data) do.call(
  paste, c(data[c(
    "nuisance_probability", "effect_profile", "sigma_g2", "method"
  )], sep = "\r")
)
if (
  nrow(results) != nrow(expected_grid) ||
  !setequal(grid_key(results), grid_key(expected_grid)) ||
  anyNA(results[required_columns])
) {
  stop("Figure 3 summary data do not contain the complete 64-cell grid.")
}

plot_data <- rbind(
  data.frame(
    nuisance_probability = results$nuisance_probability,
    effect_profile = results$effect_profile,
    sigma_g2 = results$sigma_g2,
    method = results$method,
    metric = "Power",
    mean = results$mean_power,
    sd = results$sd_power
  ),
  data.frame(
    nuisance_probability = results$nuisance_probability,
    effect_profile = results$effect_profile,
    sigma_g2 = results$sigma_g2,
    method = results$method,
    metric = "Empirical FDR",
    mean = results$mean_fdr,
    sd = results$sd_fdr
  )
)
plot_data$lower <- pmax(0, plot_data$mean - plot_data$sd)
plot_data$upper <- pmin(1, plot_data$mean + plot_data$sd)
plot_data$x_position <- match(plot_data$sigma_g2, sigma_grid)
plot_data$method <- factor(plot_data$method, levels = methods)
plot_data$metric <- factor(
  plot_data$metric, levels = c("Power", "Empirical FDR")
)

effect_labels <- c(
  weak = "Effects 0.20-0.50",
  moderate = "Effects 0.40-0.70"
)
format_probability <- function(probability) {
  sub("[.]$", "", sub("0+$", "", formatC(
    probability, format = "f", digits = 2
  )))
}
make_panel_label <- function(probability, effect_profile) {
  sprintf(
    "atop(P(pi == 1) == %s, '%s')",
    format_probability(probability),
    effect_labels[[effect_profile]]
  )
}
plot_data$panel <- mapply(
  make_panel_label,
  plot_data$nuisance_probability,
  plot_data$effect_profile,
  USE.NAMES = FALSE
)
panel_levels <- unlist(lapply(
  c(0.05, 0.10),
  function(probability) vapply(
    c("weak", "moderate"),
    function(effect_profile) make_panel_label(probability, effect_profile),
    character(1)
  )
), use.names = FALSE)
plot_data$panel <- factor(plot_data$panel, levels = panel_levels)

method_colors <- c(
  "SuSiE" = "#D55E00",
  "SuSiE-inf (MoM)" = "#E69F00",
  "SuSiE-ash" = "#CC79A7",
  "susieLMM (query controls)" = "#0072B2"
)
method_shapes <- c(
  "SuSiE" = 16,
  "SuSiE-inf (MoM)" = 17,
  "SuSiE-ash" = 15,
  "susieLMM (query controls)" = 8
)

figure <- ggplot(
  plot_data,
  aes(
    x = x_position, y = mean,
    color = method, fill = method, group = method
  )
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.10,
    color = NA
  ) +
  geom_line(linewidth = 1.05) +
  geom_point(aes(shape = method), size = 2.4, stroke = 0.9) +
  facet_grid(
    metric ~ panel,
    switch = "y",
    labeller = labeller(panel = label_parsed)
  ) +
  scale_x_continuous(
    breaks = seq_along(sigma_grid),
    labels = as.character(sigma_grid),
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) +
  scale_color_manual(values = method_colors, drop = FALSE) +
  scale_fill_manual(values = method_colors, drop = FALSE) +
  scale_shape_manual(values = method_shapes, drop = FALSE) +
  labs(
    x = expression("structured variance (" * sigma[g]^2 * ")"),
    y = NULL,
    color = NULL,
    fill = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 17) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(face = "bold", size = 17),
    strip.text.x = element_text(lineheight = 1.05),
    strip.text.y.left = element_text(angle = 90, size = 17),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.text = element_text(size = 15.5),
    legend.position = "bottom",
    legend.text = element_text(size = 15),
    legend.key.width = grid::unit(1.35, "cm"),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(0.55, "lines"),
    plot.margin = margin(t = 14, r = 7, b = 7, l = 7)
  ) +
  guides(
    color = guide_legend(nrow = 1, byrow = TRUE),
    fill = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  )

output_file <- file.path(
  repo_root, "inst", "manuscript", "figures", "Figure3.pdf"
)
png_file <- file.path(
  repo_root, "inst", "manuscript", "figures", "Figure3.png"
)
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
ggsave(output_file, figure, width = 15.5, height = 7.2)
ggsave(png_file, figure, width = 15.5, height = 7.2, dpi = 180)
message("Wrote ", output_file)
message("Wrote ", png_file)
