#!/usr/bin/env Rscript

# Validate and plot the isolated ten-replicate, four-method Figure 2 pilot.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
script_dir <- dirname(script_file)
repo_root <- normalizePath(file.path(script_dir, "..", "..", "..", ".."))
result_dir <- file.path(
  repo_root, "inst", "manuscript", "simulations", "results",
  "figure2_four_method_pilot"
)

expected_reps <- 10L
architectures <- c("Identity", "Block", "ER", "AR1")
methods <- c("SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash", "susieLMM")
sigma_grid <- c(0.1, 1, 4, 10)

input_files <- file.path(result_dir, sprintf("rep_%03d.rds", seq_len(expected_reps)))
if (any(!file.exists(input_files))) {
  stop("Missing pilot replicate files: ", paste(basename(input_files[!file.exists(input_files)]), collapse = ", "))
}
replicates <- bind_rows(lapply(input_files, readRDS))

expected_grid <- expand.grid(
  rep = seq_len(expected_reps),
  arch = architectures,
  sigma_g2 = sigma_grid,
  method = methods,
  stringsAsFactors = FALSE
)
observed_grid <- replicates %>% count(rep, arch, sigma_g2, method, name = "count")
grid_check <- expected_grid %>%
  left_join(observed_grid, by = c("rep", "arch", "sigma_g2", "method"))
if (
  nrow(replicates) != nrow(expected_grid) ||
  anyNA(grid_check$count) ||
  any(grid_check$count != 1L)
) {
  stop("The pilot result set is not a complete replicate-by-condition grid.")
}
if (any(!is.na(replicates$error) & nzchar(replicates$error))) {
  stop("At least one pilot fit failed; inspect the replicate files.")
}
if (anyNA(replicates[c("power", "fdr")])) {
  stop("At least one pilot fit has missing metrics.")
}

diagnostics <- replicates %>%
  group_by(method) %>%
  summarise(
    n_fits = n(),
    n_converged = sum(converged %in% TRUE),
    n_nonconverged = sum(converged %in% FALSE),
    n_unknown = sum(is.na(converged)),
    n_with_warnings = sum(!is.na(warning) & nzchar(warning)),
    .groups = "drop"
  )
write.csv(
  diagnostics,
  file.path(result_dir, "pilot_diagnostics.csv"),
  row.names = FALSE,
  quote = FALSE
)

summary_results <- replicates %>%
  group_by(arch, sigma_g2, method) %>%
  summarise(
    n_replicates = n(),
    mean_power = mean(power),
    sd_power = sd(power),
    mean_fdr = mean(fdr),
    sd_fdr = sd(fdr),
    .groups = "drop"
  ) %>%
  mutate(
    arch = factor(arch, levels = architectures),
    method = factor(method, levels = methods)
  ) %>%
  arrange(arch, sigma_g2, method)
write.csv(
  transform(summary_results, arch = as.character(arch), method = as.character(method)),
  file.path(result_dir, "pilot_summary.csv"),
  row.names = FALSE,
  quote = FALSE
)

plot_data <- bind_rows(
  transmute(
    summary_results,
    arch, sigma_g2, method, metric = "Power",
    mean = mean_power, sd = sd_power
  ),
  transmute(
    summary_results,
    arch, sigma_g2, method, metric = "Empirical FDR",
    mean = mean_fdr, sd = sd_fdr
  )
) %>%
  mutate(
    lower = pmax(0, mean - sd),
    upper = pmin(1, mean + sd),
    x = match(sigma_g2, sigma_grid),
    metric = factor(metric, levels = c("Power", "Empirical FDR"))
  )

method_colors <- c(
  "SuSiE" = "#D55E00",
  "SuSiE-inf (MoM)" = "#E69F00",
  "SuSiE-ash" = "#CC79A7",
  "susieLMM" = "#0072B2"
)
method_shapes <- c(
  "SuSiE" = 16,
  "SuSiE-inf (MoM)" = 17,
  "SuSiE-ash" = 15,
  "susieLMM" = 8
)

figure <- ggplot(
  plot_data,
  aes(x = x, y = mean, color = method, fill = method, group = method)
) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.08, color = NA) +
  geom_line(linewidth = 1.05) +
  geom_point(aes(shape = method), size = 2.5, stroke = 0.9) +
  facet_grid(metric ~ arch, switch = "y", scales = "free_y") +
  scale_x_continuous(
    breaks = seq_along(sigma_grid),
    labels = as.character(sigma_grid),
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25), limits = c(0, 1)) +
  scale_color_manual(values = method_colors, drop = FALSE) +
  scale_fill_manual(values = method_colors, drop = FALSE) +
  scale_shape_manual(values = method_shapes, drop = FALSE) +
  labs(
    title = "Figure 2 four-method pilot (10 paired replicates)",
    x = expression(sigma[g]^2),
    y = NULL,
    color = NULL,
    fill = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.spacing.y = grid::unit(1.0, "lines")
  ) +
  guides(
    color = guide_legend(nrow = 1, byrow = TRUE),
    fill = guide_legend(nrow = 1, byrow = TRUE),
    shape = guide_legend(nrow = 1, byrow = TRUE)
  )

pdf_file <- file.path(result_dir, "Figure2_four_method_pilot.pdf")
png_file <- file.path(result_dir, "Figure2_four_method_pilot.png")
ggsave(pdf_file, figure, width = 13, height = 8)
ggsave(png_file, figure, width = 13, height = 8, dpi = 180)

message("Wrote ", pdf_file)
message("Wrote ", png_file)
print(diagnostics)
