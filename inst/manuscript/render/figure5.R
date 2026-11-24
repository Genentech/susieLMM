#!/usr/bin/env Rscript
# Replot the adopted matched-scaling Figure 5 from its frozen aggregate curves.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
script <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)))
root <- file.path(dirname(script), 'inputs/figure5')
output <- normalizePath(args[1])
long <- read.csv(file.path(root, "maximum_pip_density.csv"))
topk <- read.csv(file.path(root, "top_k_accuracy.csv"))
methods <- c("SuSiE", "susieLMM", "PC-SuSiE")
stopifnot(nrow(long) == 3L * 4096L, nrow(topk) == 800L,
          setequal(long$Method, methods),
          setequal(topk$Method, c(methods, "Random")),
          all(topk$n == 14025L), !anyNA(long), !anyNA(topk))
colors <- c("SuSiE"="#d95f02", "susieLMM"="#1f78b4",
            "PC-SuSiE"="#1b9e77", "Random"="gray50")
theme_set(theme_classic(base_size=12) +
          theme(legend.title=element_blank(), legend.position="bottom"))
panel_a <- ggplot(long, aes(pip, density, color=Method)) +
  geom_line(linewidth=.8) +
  scale_x_continuous(limits=c(0,1), breaks=seq(0,1,.2)) +
  scale_color_manual(values=colors, breaks=methods) +
  labs(title="Non-targeting controls",
       subtitle="Jost NTCs vs Replogle fingerprints\nNo target expected",
       x="Maximum PIP across genes", y="Density")
panel_b <- ggplot(topk, aes(K, Accuracy, color=Method)) +
  geom_line(aes(linetype=Method), linewidth=.85) +
  scale_color_manual(values=colors, breaks=c(methods,"Random")) +
  scale_linetype_manual(values=setNames(c(rep("solid",3),"dashed"), names(colors)),
                        breaks=c(methods,"Random")) +
  scale_y_continuous(labels=scales::label_percent(accuracy=1)) +
  labs(title="Perturbed cells",
       subtitle="Jost perturbed cells vs Replogle fingerprints\nKnown target should rank highly",
       x="Rank (K)", y="% of cells whose target ranked in top K")
figure <- (panel_a | panel_b) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(face="bold", size=16),
        plot.title=element_text(face="bold", size=14),
        plot.subtitle=element_text(size=11, lineheight=1.15,
                                   margin=margin(b=9)))
for (ext in c("pdf", "png")) {
  ggsave(file.path(output, paste0("Figure5.",ext)), figure,
         width=11.5, height=5.6, dpi=220)
}
# Retain the plotted coordinates for an exact readback against frozen summaries.
stopifnot(identical(panel_a$data, long), identical(panel_b$data, topk))
message("FIGURE5_AGGREGATE_READBACK_OK")
