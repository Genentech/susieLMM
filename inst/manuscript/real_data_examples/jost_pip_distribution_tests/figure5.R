#!/usr/bin/env Rscript
# Assemble the accepted maximum-PIP density and Top-K figure from aggregates.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
script_dir <- Sys.getenv("JOST_PIP_TEST_SCRIPT_DIR", dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))))
repo <- normalizePath(file.path(script_dir, "../../../.."))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
read_summary <- function(name) read.csv(file.path(script_dir, "summary", name))
max_density <- read_summary("maximum_pip_density.csv")
topk <- read_summary("top_k_accuracy.csv")
methods <- c("SuSiE", "susieLMM")
stopifnot(setequal(unique(topk$Method), methods), all(topk$n == 14025),
          nrow(topk) == 400, !anyDuplicated(topk[c("K", "Method")]),
          all(is.finite(topk$Accuracy)), all(topk$Accuracy >= 0 & topk$Accuracy <= 1))
for (method in methods) {
  stopifnot(identical(sort(topk$K[topk$Method == method]), 1:200))
  for (d in list(max_density)) {
    values <- d[d$method == method, ]
    stopifnot(nrow(values) > 0, all(is.finite(values$pip)),
              all(is.finite(values$density)), all(values$density >= 0),
              min(values$pip) == 0, max(values$pip) == 1,
              all(diff(values$pip) > 0))
  }
}

colors <- c("SuSiE"="#d95f02", "susieLMM"="#1f78b4")
method_scale <- function() scale_color_manual(values=colors, breaks=methods)
panel_theme <- theme_classic(base_size=15) + theme(
  legend.title=element_blank(), legend.position="bottom",
  plot.title=element_text(face="bold", size=16),
  plot.subtitle=element_text(size=12),
  plot.tag=element_text(face="bold", size=18),
  axis.title=element_text(size=14),
  plot.margin=margin(6, 10, 6, 6))

pa <- ggplot(max_density, aes(pip, density, color=method)) +
  geom_line(linewidth=0.9) + method_scale() +
  scale_x_continuous(breaks=seq(0, 1, 0.2), limits=c(0, 1)) +
  scale_y_continuous(expand=expansion(mult=c(0, 0.05))) +
  labs(x="Maximum PIP", y="Density", title="Maximum PIP in NTCs",
       subtitle="2,110 matched cells") + panel_theme
pb <- ggplot(topk, aes(K, Accuracy, color=Method)) +
  geom_line(data=data.frame(K=1:200, Accuracy=(1:200)/4098),
            aes(K, Accuracy), inherit.aes=FALSE, color="gray50",
            linetype="dashed", linewidth=0.7) +
  geom_line(linewidth=0.9) + method_scale() +
  annotate("text", x=155, y=0.061, label="Random", color="gray40", size=4) +
  scale_x_continuous(breaks=c(1, 50, 100, 150, 200), limits=c(1, 200)) +
  scale_y_continuous(labels=scales::label_percent(accuracy=1),
    breaks=seq(0, 0.3, 0.1), limits=c(0, 0.34), expand=expansion(mult=c(0, 0))) +
  labs(x=expression(K), y=expression(paste("Top-", K, " accuracy")),
       title="Known-target ranking", subtitle="14,025 perturbed cells") + panel_theme
fig <- (pa | pb) + plot_layout(guides="collect") +
  plot_annotation(tag_levels="A") & theme(legend.position="bottom")
fig_dir <- file.path(repo, "inst/manuscript/figures")
named_pdf <- file.path(fig_dir, "Figure5_two_panel_density_crossvalidated.pdf")
named_png <- file.path(fig_dir, "Figure5_two_panel_density_crossvalidated.png")
ggsave(named_pdf, fig, width=9.2, height=4.3, device=cairo_pdf)
ggsave(named_png, fig, width=9.2, height=4.3, dpi=200, bg="white")
stopifnot(file.copy(named_pdf, file.path(fig_dir, "Figure5.pdf"), overwrite=TRUE),
          file.copy(named_png, file.path(fig_dir, "Figure5.png"), overwrite=TRUE))
message("Wrote active Figure5.pdf/png and named two-panel density copies.")
