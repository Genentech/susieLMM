#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
input <- commandArgs(trailingOnly = TRUE)
summary_file <- if (length(input)) input[1] else file.path(dirname(script), "summary.csv")
output_dir <- if (length(input) > 1L) input[2] else
  file.path(dirname(script), "..", "..", "figures")
results <- read.csv(summary_file)
architectures <- c("Identity", "Block", "ER", "AR1")
sigma_grid <- c(0.1, 1, 4, 10)
kappa_grid <- c(0, 0.25, 0.5, 0.75, 1)
stopifnot(nrow(results) == 80L, all(results$n_replicates == 100L))
plot_data <- rbind(
  data.frame(results[c("arch", "sigma_g2", "kappa")], metric = "Power",
             mean = results$mean_power, sd = results$sd_power),
  data.frame(results[c("arch", "sigma_g2", "kappa")], metric = "Empirical FDR",
             mean = results$mean_fdr, sd = results$sd_fdr))
plot_data$arch <- factor(plot_data$arch, levels = architectures)
plot_data$metric <- factor(plot_data$metric, levels = c("Power", "Empirical FDR"))
plot_data$kappa <- factor(plot_data$kappa, levels = kappa_grid)
plot_data$x <- match(plot_data$sigma_g2, sigma_grid)
plot_data$lower <- pmax(0, plot_data$mean - plot_data$sd)
plot_data$upper <- pmin(1, plot_data$mean + plot_data$sd)
colors <- c("#0072B2", "#009E73", "#E69F00", "#CC79A7", "#D55E00")
figure <- ggplot(plot_data, aes(x, mean, color = kappa, fill = kappa, group = kappa)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.08, color = NA) +
  geom_line(linewidth = 1.05) +
  geom_point(aes(shape = kappa), size = 2.7, stroke = 0.9) +
  facet_grid(metric ~ arch, switch = "y") +
  scale_x_continuous(breaks = 1:4, labels = as.character(sigma_grid)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  scale_color_manual(values = colors) + scale_fill_manual(values = colors) +
  scale_shape_manual(values = c(16, 17, 15, 18, 8)) +
  labs(x = expression(sigma[g]^2), y = NULL,
       color = expression(kappa), fill = expression(kappa), shape = expression(kappa)) +
  theme_bw(base_size = 17) +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text = element_text(face = "bold", size = 17),
        axis.title.x = element_text(face = "bold", size = 18),
        axis.text = element_text(size = 15.5), legend.position = "bottom",
        legend.text = element_text(size = 15), legend.key.width = grid::unit(1.35, "cm"),
        panel.grid.minor = element_blank(), panel.spacing.y = grid::unit(1.2, "lines")) +
  guides(color = guide_legend(nrow = 1), fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, "covariance_misspecification.pdf"), figure, width = 15.5, height = 7.2)
ggsave(file.path(output_dir, "covariance_misspecification.png"), figure, width = 15.5, height = 7.2, dpi = 180)
