#!/usr/bin/env Rscript

# Reproduce manuscript Figure 2 from its checked-in 100-replicate summary.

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

summary_file <- file.path(simulation_dir, "figure2", "summary.csv")
if (!file.exists(summary_file)) {
  stop(
    "Figure 2 summary data are missing: ", summary_file,
    ". Run figure2/submit.sh to regenerate the benchmark."
  )
}
results <- read.csv(summary_file, stringsAsFactors = FALSE, check.names = FALSE)

architectures <- c("Identity", "Block", "ER", "AR1")
methods <- c("SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash", "susieLMM")
sigma_grid <- c(0.1, 1, 4, 10)
required_columns <- c(
  "arch", "sigma_g2", "method", "n_replicates",
  "mean_power", "sd_power", "mean_fdr", "sd_fdr"
)
if (!all(required_columns %in% names(results))) {
  stop("Figure 2 summary data do not contain the required columns.")
}

expected_grid <- expand.grid(
  arch = architectures,
  sigma_g2 = sigma_grid,
  method = methods,
  stringsAsFactors = FALSE
)
grid_key <- function(data) {
  do.call(paste, c(data[c("arch", "sigma_g2", "method")], sep = "\r"))
}
if (
  nrow(results) != nrow(expected_grid) ||
  !setequal(grid_key(results), grid_key(expected_grid)) ||
  anyNA(results[required_columns]) ||
  any(results$n_replicates != 100L)
) {
  stop("Figure 2 summary data do not contain the complete 100-replicate grid.")
}

plot_data <- rbind(
  data.frame(
    arch = results$arch,
    sigma_g2 = results$sigma_g2,
    method = results$method,
    metric = "Power",
    mean = results$mean_power,
    sd = results$sd_power
  ),
  data.frame(
    arch = results$arch,
    sigma_g2 = results$sigma_g2,
    method = results$method,
    metric = "Empirical FDR",
    mean = results$mean_fdr,
    sd = results$sd_fdr
  )
)
plot_data$lower <- pmax(0, plot_data$mean - plot_data$sd)
plot_data$upper <- pmin(1, plot_data$mean + plot_data$sd)
plot_data$arch <- factor(plot_data$arch, levels = architectures)
plot_data$method <- factor(plot_data$method, levels = methods)
plot_data$metric <- factor(
  plot_data$metric,
  levels = c("Power", "Empirical FDR")
)
plot_data$x <- match(plot_data$sigma_g2, sigma_grid)

axis_limits <- expand.grid(
  arch = architectures,
  metric = c("Power", "Empirical FDR"),
  endpoint = c("lower", "upper"),
  stringsAsFactors = FALSE
)
axis_limits$x <- 1
axis_limits$y <- ifelse(axis_limits$endpoint == "lower", 0, 1)
axis_limits$arch <- factor(axis_limits$arch, levels = architectures)
axis_limits$metric <- factor(
  axis_limits$metric,
  levels = c("Power", "Empirical FDR")
)

figure <- ggplot(
  plot_data,
  aes(x = x, y = mean, color = method, fill = method, group = method)
) +
  geom_blank(
    data = axis_limits,
    aes(x = x, y = y),
    inherit.aes = FALSE
  ) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.10, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(aes(shape = method), size = 2.7, stroke = 0.9) +
  facet_grid(metric ~ arch, switch = "y", scales = "free_y") +
  scale_x_continuous(
    breaks = seq_along(sigma_grid),
    labels = as.character(sigma_grid)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    limits = c(0, 1)
  ) +
  scale_color_manual(values = c(
    "SuSiE" = "#D55E00",
    "SuSiE-inf (MoM)" = "#E69F00",
    "SuSiE-ash" = "#CC79A7",
    "susieLMM" = "#0072B2"
  )) +
  scale_fill_manual(values = c(
    "SuSiE" = "#D55E00",
    "SuSiE-inf (MoM)" = "#E69F00",
    "SuSiE-ash" = "#CC79A7",
    "susieLMM" = "#0072B2"
  )) +
  scale_shape_manual(values = c(
    "SuSiE" = 16,
    "SuSiE-inf (MoM)" = 17,
    "SuSiE-ash" = 15,
    "susieLMM" = 8
  )) +
  labs(
    x = expression(sigma[g]^2), y = NULL,
    color = NULL, fill = NULL, shape = NULL
  ) +
  theme_bw(base_size = 17) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(face = "bold", size = 17),
    strip.text.y.left = element_text(size = 17),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.text = element_text(size = 15.5),
    legend.position = "bottom",
    legend.text = element_text(size = 15),
    legend.key.width = grid::unit(1.35, "cm"),
    panel.grid.minor = element_blank(),
    panel.spacing.y = grid::unit(1.2, "lines")
  ) +
  guides(
    color = guide_legend(nrow = 1, byrow = TRUE),
    fill = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  )

output_file <- file.path(
  repo_root, "inst", "manuscript", "figures", "Figure2.pdf"
)
png_file <- file.path(
  repo_root, "inst", "manuscript", "figures", "Figure2.png"
)
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
ggsave(output_file, figure, width = 15.5, height = 7.2)
ggsave(png_file, figure, width = 15.5, height = 7.2, dpi = 180)
message("Wrote ", normalizePath(output_file))
message("Wrote ", normalizePath(png_file))
