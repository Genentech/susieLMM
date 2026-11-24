#!/usr/bin/env Rscript

# Reproduce manuscript Figure 2 from its checked-in 100-replicate summary.

suppressPackageStartupMessages({library(ggplot2); library(grid); library(gtable)})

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
    x = expression("structured variance (" * sigma[g]^2 * ")"), y = NULL,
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


original_figure <- figure
figure <- figure + facet_grid(metric ~ arch, switch = "y", scales = "free_y",
  labeller = labeller(arch = c(Identity = "Identity", Block = "Block",
                              ER = "Erdos-Renyi", AR1 = "Autoregressive")))
figure <- figure + labs(x = expression("structured variance (" * sigma[g]^2 * ")"))
# These ten-gene matrices are replicate 1's first module (seed 1), frozen
# from figure2/worker.R. The simulation is not rerun during rendering.
cartoon_dir <- file.path(simulation_dir, '../render/inputs/figure2')
blocks <- setNames(lapply(architectures, function(a) {
  m <- unname(as.matrix(read.csv(file.path(cartoon_dir, paste0(a, '_module.csv')))))
  stopifnot(identical(dim(m), c(10L,10L)), isTRUE(all.equal(m,t(m))),
            all(diag(m)==1), min(eigen(m,symmetric=TRUE)$values)>0)
  m
}), architectures)
# Keep native ggplot layers and numerical coordinates completely unchanged.
g <- ggplotGrob(figure)
panels <- g$layout[grepl('^panel-', g$layout$name),]
cols <- sort(unique(panels$l))
strip_bottom <- max(g$layout$b[grepl('^strip-t',g$layout$name)])
g <- gtable_add_rows(g, unit(2.00,'in'), pos=strip_bottom)
cartoon_row <- strip_bottom+1L
palette <- colorRampPalette(c('#285B96','#FFFFFF','#B6363B'))(201)
for (i in seq_along(architectures)) {
  m <- blocks[[i]]
  tile <- expand.grid(col=1:10,row=1:10)
  tile$value <- m[cbind(tile$row,tile$col)]
  fills <- palette[pmax(1L,pmin(201L,round((tile$value+1)*100)+1L))]
  square <- gTree(children=gList(
    rectGrob(x=(tile$col-.5)/10,y=1-(tile$row-.5)/10,
             width=.1,height=.1,gp=gpar(fill=fills,col='#E0E0E0',lwd=.3)),
    rectGrob(gp=gpar(fill=NA,col='#555555',lwd=.7))
  ), vp=viewport(x=.5,y=.5,width=unit(1.80,'in'),height=unit(1.80,'in')))
  cartoon <- grobTree(square)
  g <- gtable_add_grob(g, cartoon,t=cartoon_row,l=cols[i],clip='off',name=paste0('cartoon-',i))
}
# Keep only one shared color legend; construction details belong in the caption.
header <- grobTree(
  textGrob('Correlation',x=.5,y=.94,gp=gpar(fontsize=12,col='#444444')),
  rectGrob(x=.5,y=seq(.16,.84,length.out=201),width=unit(.14,'in'),height=.68/200,
           gp=gpar(fill=palette,col=NA)),
  textGrob(c('-1','0','1'),x=unit(.5,'npc')+unit(.14,'in'),y=c(.16,.5,.84),
           just='left',gp=gpar(fontsize=11)))
g <- gtable_add_grob(g, header,t=cartoon_row,l=cols[2],r=cols[3],clip='off',name='covariance-legend')
# Equality audit of all original layer data; cartoons are independent grid grobs.
stopifnot(identical(ggplot_build(original_figure)$data,ggplot_build(figure)$data))
args <- commandArgs(trailingOnly=TRUE)
output_dir <- if (length(args)) args[1] else file.path(simulation_dir, '../figures')
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
ggsave(file.path(output_dir,'Figure2.pdf'),g,width=15.5,height=9.2,device=cairo_pdf)
ggsave(file.path(output_dir,'Figure2.png'),g,width=15.5,height=9.2,dpi=150,bg='white')
message('Figure 2: four methods and all original plot layers retained.')
