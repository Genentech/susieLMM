#!/usr/bin/env Rscript
# Replot the adopted matched-scaling Figure 5 from its aggregate curves and credible-set counts.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
script <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)))
root <- file.path(dirname(script), 'inputs/figure5')
output <- normalizePath(args[1])
density <- read.csv(file.path(root, "maximum_pip_density.csv"))
accuracy <- read.csv(file.path(root, "top_k_accuracy.csv"))
methods <- c("SuSiE", "susieLMM", "PC-SuSiE")
stopifnot(nrow(density) == 3L * 4096L, nrow(accuracy) == 800L,
          setequal(density$Method, methods),
          setequal(accuracy$Method, c(methods, "Random")),
          all(accuracy$n == 14025L), !anyNA(density), !anyNA(accuracy))
cols <- c("SuSiE"="#d95f02", "susieLMM"="#1f78b4", "PC-SuSiE"="#1b9e77")
counts <- read.csv(file.path(root, "ntc_set_histogram.csv"))
counts$method <- factor(counts$method, levels=methods)
stopifnot(nrow(counts) == 24L, !anyNA(counts),
          all(table(counts$method, counts$sets) == 1L),
          all(tapply(counts$cells, counts$method, sum) == 2110L))
total_sets <- tapply(counts$sets * counts$cells, counts$method, sum)
theme_set(theme_classic(base_size=12) +
          theme(plot.title=element_text(face="bold", size=14),
                plot.subtitle=element_text(size=10.5, margin=margin(b=6)),
                plot.tag=element_text(face="bold", size=15),
                legend.title=element_blank(), legend.position="none"))
height <- max(density$density) * 1.12
ideal <- "Ideal (maximum PIP = 0)"
ideal_path <- data.frame(pip=c(0,0,1), density=c(height,0,0), Method=ideal)
curves <- rbind(density[order(density$Method, density$pip), ], ideal_path)
lines <- c(methods, ideal)
a <- ggplot(curves, aes(pip, density, colour=Method, linetype=Method)) +
  geom_path(linewidth=.75) +
  annotate("segment", x=0, xend=0, y=height*.965, yend=height,
           arrow=grid::arrow(length=grid::unit(1.6, "mm")), linewidth=.55) +
  scale_x_continuous(breaks=seq(0, 1, .2), expand=expansion(mult=c(.04,.02))) +
  scale_color_manual(values=setNames(c(unname(cols), "black"), lines), breaks=lines) +
  scale_linetype_manual(values=setNames(c(rep("solid",3), "dashed"), lines), breaks=lines) +
  labs(title="Non-targeting controls", subtitle="2,110 cells with no targeting guide",
       x="Maximum PIP across fingerprints", y="Density") +
  theme(legend.position="inside", legend.position.inside=c(.97,.94),
        legend.justification=c(1,1), legend.background=element_blank(),
        legend.key.height=grid::unit(.43, "cm"), legend.key.width=grid::unit(.85,"cm"))
b <- ggplot(subset(accuracy, Method!="Random"), aes(K, Accuracy, colour=Method)) +
  geom_line(linewidth=.8) +
  geom_line(data=subset(accuracy, Method=="Random"), colour="grey45", linetype="dashed",
            linewidth=.65) +
  annotate("text", x=158, y=.054, label="Random", colour="grey35", size=3.2) +
  scale_color_manual(values=cols, breaks=methods) +
  scale_y_continuous(labels=scales::label_percent(accuracy=1)) +
  labs(title="Perturbed cells", subtitle="14,025 cells with a known target",
       x="Rank (K)", y="Cells with target in top K")
total_labels <- paste0(methods, " (", total_sets[methods], " sets)")
dodge <- position_dodge(width=.90)
# Offset the middle label in the zero bin so the four-digit counts read separately.
counts$label_vjust <- ifelse(counts$sets==0 & counts$method=="susieLMM", -1.5, -.4)
cplot <- ggplot(counts, aes(sets, cells, fill=method, group=method)) +
  geom_col(width=.80, position=dodge) +
  geom_text(aes(label=scales::comma(cells, accuracy=1), vjust=label_vjust), size=2.85,
            position=dodge, show.legend=FALSE) +
  scale_fill_manual(values=cols, breaks=methods, labels=total_labels) +
  scale_x_continuous(breaks=0:max(counts$sets), expand=expansion(add=.5)) +
  scale_y_continuous(trans="log1p", breaks=c(0,1,10,100,1000),
                     labels=scales::label_comma(), expand=expansion(mult=c(0,.16))) +
  labs(title="False positives in non-targeting controls",
       x="Number of false positive sets per cell", y="Number of cells") +
  theme(legend.position="inside", legend.position.inside=c(.98,.97),
        legend.justification=c(1,1), legend.direction="horizontal",
        legend.background=element_blank(), legend.key.size=grid::unit(.39,"cm"))
fig <- (a + b + cplot + plot_layout(design="AB\nCC", heights=c(1.02,1)) +
        plot_annotation(tag_levels=list(c("A", "C", "B"))))
for (ext in c("pdf","png")) {
  ggsave(file.path(output, paste0("Figure5.", ext)), fig,
         width=8.8, height=6.65, dpi=200, bg="white")
}
