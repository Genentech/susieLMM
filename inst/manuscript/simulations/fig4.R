#!/usr/bin/env Rscript

# Reproduce manuscript Figure 4 from the completed accumulation simulation.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(tidyr)
})

script_argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_argument) != 1L) {
  stop("Run this file with Rscript so the repository path can be determined.")
}
script_file <- normalizePath(sub("^--file=", "", script_argument))
simulation_dir <- dirname(script_file)
repo_root <- normalizePath(file.path(simulation_dir, "..", "..", ".."))

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[[1L]] else {
  file.path(simulation_dir, "results", "figure4")
}
output_file <- if (length(args) >= 2L) args[[2L]] else {
  file.path(repo_root, "inst", "manuscript", "figures", "Figure4.pdf")
}
additional_dir <- if (length(args) >= 3L) args[[3L]] else {
  file.path(simulation_dir, "results", "figure4_additional_methods")
}
ash_completion_dir <- if (length(args) >= 4L) args[[4L]] else {
  file.path(simulation_dir, "results", "figure4_ash_completion")
}

total_reps <- 100L
excluded_nonconverged_inf_reps <- c(
  3L, 7L, 26L, 38L, 43L, 48L, 55L, 61L,
  72L, 73L, 84L, 91L, 96L, 99L, 100L
)
included_reps <- setdiff(seq_len(total_reps), excluded_nonconverged_inf_reps)

n_values <- c(100, 500, 1000, 5000, 10000)
sigma_g2_values <- c(0.1, 1, 4, 10)
summary_input <- Sys.getenv("FIGURE4_SUMMARY", "")
if (nzchar(summary_input)) {
  # Replot the aggregate snapshot without loading individual simulation fits.
  plot_data <- read.csv(summary_input, stringsAsFactors = FALSE)
  methods <- c("SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash", "susieLMM")
  metrics <- c("Power", "Empirical FDR")
  stopifnot(
    nrow(plot_data) == 160L,
    !anyNA(plot_data),
    !anyDuplicated(plot_data[c("n", "sigma_g2", "metric", "method")]),
    setequal(plot_data$n, n_values),
    setequal(plot_data$sigma_g2, sigma_g2_values),
    setequal(plot_data$metric, metrics),
    setequal(plot_data$method, methods),
    all(plot_data$n_replicates == ifelse(plot_data$method == methods[2], 85L, 100L)),
    all(is.finite(as.matrix(plot_data[c("mean", "sd", "lower", "upper")]))),
    all(plot_data$mean >= 0 & plot_data$mean <= 1),
    all(plot_data$sd >= 0),
    all(abs(plot_data$lower - pmax(0, plot_data$mean - plot_data$sd)) < 1e-12),
    all(abs(plot_data$upper - pmin(1, plot_data$mean + plot_data$sd)) < 1e-12)
  )
  plot_data$metric <- factor(plot_data$metric, levels = metrics)
  plot_data$method <- factor(plot_data$method, levels = methods)
  plot_data$sigma_g2_label <- factor(plot_data$sigma_g2,
    levels = sigma_g2_values, labels = paste0("sigma[g]^2==", sigma_g2_values))
} else {
  file_list <- list.files(
    input_dir,
    pattern = "^rep_sim4_[0-9]+[.]rds$",
    full.names = TRUE
  )
  if (length(file_list) == 0L) {
    stop("No Figure 4 replicate files found in ", input_dir)
  }
  all_data <- bind_rows(lapply(file_list, readRDS))

  required_columns <- c(
    "rep", "n", "sigma_g2", "rho", "block_sizes", "susieR_version",
    "susieLMM_version", "susie_max_iter", "converged_lmm", "converged_std",
    "pow_lmm", "fdr_lmm", "pow_std", "fdr_std", "covariance_estimator"
  )
  missing_columns <- setdiff(required_columns, names(all_data))
  if (length(missing_columns) > 0L) {
    stop("Replicate files are missing columns: ", paste(missing_columns, collapse = ", "))
  }

  if (anyNA(all_data$covariance_estimator) ||
      any(all_data$covariance_estimator != "corpcor::cov.shrink(t(X))/mean(diag(S))")) {
    stop("Figure 4 requires the estimated-covariance results; old oracle fits cannot be used.")
  }

  block_props <- c(0.4, 0.3, 0.1, 0.1, 0.05, rep(0.01, 5))
  expected_block_sizes <- setNames(
    vapply(
      n_values,
      function(n) paste(as.integer(n * block_props), collapse = ";"),
      character(1)
    ),
    as.character(n_values)
  )
  base_expected_grid <- expand.grid(
    rep = seq_len(total_reps),
    n = n_values,
    sigma_g2 = sigma_g2_values
  )
  observed_grid <- all_data %>% count(rep, n, sigma_g2, name = "count")
  grid_check <- base_expected_grid %>%
    left_join(observed_grid, by = c("rep", "n", "sigma_g2"))
  if (nrow(all_data) != nrow(base_expected_grid) ||
      any(is.na(grid_check$count)) || any(grid_check$count != 1L)) {
    stop("The Figure 4 result set is not a complete 100-replicate grid.")
  }
  observed_block_sizes <- expected_block_sizes[as.character(all_data$n)]
  if (any(all_data$block_sizes != observed_block_sizes)) {
    stop("One or more Figure 4 records use unexpected block sizes.")
  }
  if (any(all_data$susieR_version != "0.16.6")) {
    stop("One or more Figure 4 records were not generated with susieR 0.16.6.")
  }
  if (any(all_data$susie_max_iter < 1000L)) {
    stop("One or more Figure 4 records use fewer than 1,000 SuSiE iterations.")
  }
  if (any(!all_data$converged_lmm) || any(!all_data$converged_std)) {
    stop("One or more Figure 4 fits did not converge.")
  }

  additional_files <- list.files(
    additional_dir,
    pattern = "^rep_sim4_additional_[0-9]+[.]rds$",
    full.names = TRUE
  )
  if (length(additional_files) == 0L) {
    stop("No additional Figure 4 method files found in ", additional_dir)
  }
  additional_data <- bind_rows(lapply(additional_files, readRDS)) %>%
    filter(rep %in% included_reps)
  additional_columns <- c(
    "rep", "n", "sigma_g2", "rho", "block_sizes", "susieR_version",
    "susieLMM_version", "susie_max_iter", "converged_replay",
    "converged_inf", "converged_ash", "pow_std_replay", "fdr_std_replay",
    "pow_inf", "fdr_inf", "pow_ash", "fdr_ash"
  )
  missing_additional_columns <- setdiff(additional_columns, names(additional_data))
  if (length(missing_additional_columns) > 0L) {
    stop(
      "Additional method files are missing columns: ",
      paste(missing_additional_columns, collapse = ", ")
    )
  }
  additional_grid <- additional_data %>% count(rep, n, sigma_g2, name = "count")
  analysis_expected_grid <- expand.grid(
    rep = included_reps,
    n = n_values,
    sigma_g2 = sigma_g2_values
  )
  additional_grid_check <- analysis_expected_grid %>%
    left_join(additional_grid, by = c("rep", "n", "sigma_g2"))
  if (!setequal(unique(additional_data$rep), included_reps) ||
      nrow(additional_data) != nrow(analysis_expected_grid) ||
      any(is.na(additional_grid_check$count)) ||
      any(additional_grid_check$count != 1L)) {
    stop(
      "The additional Figure 4 result set does not contain the expected ",
      "85 converged replicates."
    )
  }
  if (any(additional_data$block_sizes !=
          expected_block_sizes[as.character(additional_data$n)])) {
    stop("One or more additional-method records use unexpected block sizes.")
  }
  if (any(additional_data$susieR_version != "0.16.6")) {
    stop("One or more additional methods were not generated with susieR 0.16.6.")
  }
  if (any(!additional_data$converged_replay) ||
      any(!additional_data$converged_inf) ||
      any(!additional_data$converged_ash)) {
    stop("One or more retained additional-method Figure 4 fits did not converge.")
  }

  replay_check <- all_data %>%
    inner_join(
      additional_data %>% select(
        rep, n, sigma_g2, pow_std_replay, fdr_std_replay
      ),
      by = c("rep", "n", "sigma_g2")
    )
  if (nrow(replay_check) != nrow(analysis_expected_grid) ||
      any(abs(replay_check$pow_std - replay_check$pow_std_replay) > 1e-12) ||
      any(abs(replay_check$fdr_std - replay_check$fdr_std_replay) > 1e-12)) {
    stop("The additional-method seed replay does not match the base Figure 4 run.")
  }

  ash_completion_files <- list.files(
    ash_completion_dir,
    pattern = "^rep_sim4_ash_completion_[0-9]+[.]rds$",
    full.names = TRUE
  )
  if (length(ash_completion_files) == 0L) {
    stop("No SuSiE-ash completion files found in ", ash_completion_dir)
  }
  ash_completion <- bind_rows(lapply(ash_completion_files, readRDS))
  ash_completion_columns <- c(
    "rep", "n", "sigma_g2", "rho", "block_sizes", "susieR_version",
    "susieLMM_version", "susie_max_iter", "converged_ash", "pow_ash",
    "fdr_ash"
  )
  missing_ash_columns <- setdiff(ash_completion_columns, names(ash_completion))
  if (length(missing_ash_columns) > 0L) {
    stop(
      "SuSiE-ash completion files are missing columns: ",
      paste(missing_ash_columns, collapse = ", ")
    )
  }
  expected_ash_completion_grid <- expand.grid(
    rep = excluded_nonconverged_inf_reps,
    n = n_values,
    sigma_g2 = sigma_g2_values
  )
  ash_completion_grid <- ash_completion %>%
    count(rep, n, sigma_g2, name = "count")
  ash_completion_check <- expected_ash_completion_grid %>%
    left_join(ash_completion_grid, by = c("rep", "n", "sigma_g2"))
  if (!setequal(unique(ash_completion$rep), excluded_nonconverged_inf_reps) ||
      nrow(ash_completion) != nrow(expected_ash_completion_grid) ||
      any(is.na(ash_completion_check$count)) ||
      any(ash_completion_check$count != 1L)) {
    stop("The SuSiE-ash completion set is not the expected 15-replicate grid.")
  }
  if (any(ash_completion$block_sizes !=
          expected_block_sizes[as.character(ash_completion$n)]) ||
      any(ash_completion$susieR_version != "0.16.6") ||
      any(!ash_completion$converged_ash)) {
    stop("One or more SuSiE-ash completion records failed validation.")
  }

  ash_data <- bind_rows(
    additional_data %>% select(rep, n, sigma_g2, pow_ash, fdr_ash),
    ash_completion %>% select(rep, n, sigma_g2, pow_ash, fdr_ash)
  )
  ash_grid <- ash_data %>% count(rep, n, sigma_g2, name = "count")
  ash_grid_check <- base_expected_grid %>%
    left_join(ash_grid, by = c("rep", "n", "sigma_g2"))
  if (nrow(ash_data) != nrow(base_expected_grid) ||
      any(is.na(ash_grid_check$count)) || any(ash_grid_check$count != 1L)) {
    stop("The combined SuSiE-ash result set is not a complete 100-replicate grid.")
  }

  all_data <- all_data %>%
    left_join(
      additional_data %>% select(rep, n, sigma_g2, pow_inf, fdr_inf),
      by = c("rep", "n", "sigma_g2")
    ) %>%
    inner_join(ash_data, by = c("rep", "n", "sigma_g2"))
  expected_inf_missing <- all_data$rep %in% excluded_nonconverged_inf_reps
  if (nrow(all_data) != nrow(base_expected_grid) ||
      any(is.na(all_data$pow_inf) != expected_inf_missing) ||
      any(is.na(all_data$fdr_inf) != expected_inf_missing)) {
    stop("SuSiE-inf missing values do not correspond exactly to the 15 skipped runs.")
  }

  denominator_check <- all_data %>%
    group_by(n, sigma_g2) %>%
    summarise(
      n_std = sum(!is.na(pow_std)),
      n_inf = sum(!is.na(pow_inf)),
      n_ash = sum(!is.na(pow_ash)),
      n_lmm = sum(!is.na(pow_lmm)),
      .groups = "drop"
    )
  if (any(denominator_check$n_std != 100L) ||
      any(denominator_check$n_inf != 85L) ||
      any(denominator_check$n_ash != 100L) ||
      any(denominator_check$n_lmm != 100L)) {
    stop("Figure 4 method-specific replicate denominators are incorrect.")
  }

  plot_data <- all_data %>%
    pivot_longer(
      cols = starts_with(c("pow", "fdr")),
      names_to = c("metric", "method"),
      names_sep = "_"
    ) %>%
    mutate(
      metric = factor(
        toupper(metric),
        levels = c("POW", "FDR"),
        labels = c("Power", "Empirical FDR")
      ),
      method = factor(
        method,
        levels = c("std", "inf", "ash", "lmm"),
        labels = c("SuSiE", "SuSiE-inf (MoM)", "SuSiE-ash", "susieLMM")
      ),
      sigma_g2_label = factor(
        sigma_g2,
        levels = sigma_g2_values,
        labels = paste0("sigma[g]^2==", sigma_g2_values)
      )
    ) %>%
    group_by(n, sigma_g2, metric, method, sigma_g2_label) %>%
    summarise(
      n_replicates = sum(!is.na(value)),
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      lower = pmax(0, mean - sd),
      upper = pmin(1, mean + sd)
    )

  summary_file <- file.path(additional_dir, "summary.csv")
  write.csv(
    plot_data %>%
      transmute(
        n, sigma_g2,
        metric = as.character(metric),
        method = as.character(method),
        n_replicates,
        mean, sd, lower, upper
      ),
    summary_file,
    row.names = FALSE
  )
}

# Match the adopted shrinkage-covariance figure rendered in the frozen run.
figure <- ggplot(
  plot_data,
  aes(factor(n), mean, color = method, fill = method, shape = method, group = method)
) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .10, color = NA) +
  geom_line(linewidth = 1.05) + geom_point(size = 2.7) +
  facet_grid(metric ~ sigma_g2_label, scales = "free_y", switch = "y",
             labeller = labeller(sigma_g2_label = label_parsed)) +
  scale_color_manual(values = c("#D55E00", "#E69F00", "#CC79A7", "#0072B2")) +
  scale_fill_manual(values = c("#D55E00", "#E69F00", "#CC79A7", "#0072B2")) +
  scale_shape_manual(values = c(16, 17, 15, 8)) +
  labs(tag = "B", x = "Number of genes (n)", y = NULL, color = NULL, fill = NULL, shape = NULL) +
  theme_bw(base_size = 16) +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(face = "bold", size = 17, angle = 90),
        axis.text.y = element_text(size = 15.5),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", panel.grid.minor = element_blank())

# Exact covariance represented as vector rectangles: 1,000 genes.
sizes <- c(400L,300L,100L,100L,50L,rep(10L,5))
stopifnot(sum(sizes)==1000L)
ends <- cumsum(sizes)/10
rects <- data.frame(lo=c(0,head(ends,-1)),hi=ends,value='0.1')
diagonal <- data.frame(lo=(0:999)/10,hi=(1:1000)/10,value='1')
allrect <- rbind(rects,diagonal)
colors <- c('0'='white','0.1'='#A9CFDF','1'='#005580')
base <- ggplot(allrect) +
  geom_rect(aes(xmin=lo,xmax=hi,ymin=lo,ymax=hi,fill=value),color=NA) +
  scale_fill_manual(values=colors,limits=names(colors),drop=FALSE,name='Correlation') +
  theme_bw(base_size=16) + theme(panel.grid=element_blank(),
    legend.position='bottom',legend.key=element_rect(color='#AAAAAA'),
    legend.key.size=grid::unit(.45,'cm'),plot.title=element_text(size=17,face='bold'),
    plot.margin=margin(10,16,10,10))
main <- base +
  scale_x_continuous(breaks=c(0,40,70,100),expand=c(0,0),labels=function(x)paste0(x,'%')) +
  scale_y_reverse(breaks=c(0,40,70,100),expand=c(0,0),labels=function(x)paste0(x,'%')) +
  coord_fixed(xlim=c(0,100),ylim=c(100,0),expand=FALSE) +
  labs(x='Genes (% of total)',y='Genes (% of total)',title='Generating covariance') +
  annotate('rect',xmin=95,xmax=100,ymin=95,ymax=100,fill=NA,color='#B35B00',linewidth=.9) +
  annotate('text',x=c(20,55,75,85,92.5),y=c(11,48,72.5,82.5,91.2),
           label=c('40%','30%','10%','10%','5%'),size=c(4.5,4.5,3.1,3.1,2.5))
zoom <- base +
  scale_x_continuous(expand=c(0,0),breaks=NULL) +
  scale_y_reverse(expand=c(0,0),breaks=NULL) +
  coord_fixed(xlim=c(95,100),ylim=c(100,95),expand=FALSE) +
  labs(x=NULL,y=NULL,title='Five smallest blocks') +
  annotate('label',x=95.5:99.5,y=95.5:99.5,label='1%',size=2.5,
           fill='white',linewidth=0,label.padding=grid::unit(.04,'lines')) +
  theme(legend.position='none',plot.title=element_text(size=12,hjust=.5,face='plain'),
        plot.margin=margin(2,2,2,2),panel.border=element_rect(color='#B35B00',linewidth=.9))

# Anchor the inset and the connector in the same gene-percent coordinates.
inset_left <- 56
inset_right <- 86
inset_top <- 8
inset_bottom <- inset_top + (inset_right - inset_left)
source_start <- tail(rects$lo, 5)[1]
source_mid <- mean(c(source_start, 100))

zoom$data <- subset(allrect, lo >= source_start)
inset_table <- ggplotGrob(zoom)
inset_panel <- inset_table$grobs[[which(inset_table$layout$name == "panel")]]
inset_panel <- grid::grobTree(grid::editGrob(inset_panel, vp = grid::viewport(clip = "on")))
panel_a <- main +
  annotate("segment", x = inset_right, y = inset_bottom, xend = source_mid,
           yend = source_start, colour = "#B35B00", linewidth = 0.5) +
  annotation_custom(inset_panel, xmin = inset_left, xmax = inset_right,
                    ymin = inset_top, ymax = inset_bottom) +
  annotate("text", x = mean(c(inset_left, inset_right)), y = 3.2,
           label = "Five smallest blocks", size = 12 / .pt) +
  labs(tag = "A")

stopifnot(source_start == 95, all(tail(rects$hi - rects$lo, 5) == 1))

figure <- (panel_a | figure) + plot_layout(widths = c(1.15, 3.5)) +
  plot_annotation() & theme(plot.tag = element_text(face = "bold", size = 22))

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
ggsave(output_file, figure, width = 20, height = 7.2)
png_file <- sub("[.]pdf$", ".png", output_file, ignore.case = TRUE)
if (!identical(png_file, output_file)) {
  ggsave(png_file, figure, width = 20, height = 7.2, dpi = 180)
}
message("Wrote ", normalizePath(output_file))
if (!identical(png_file, output_file)) {
  message("Wrote ", normalizePath(png_file))
}
message(
  "Used 100 replicates for SuSiE, SuSiE-ash, and susieLMM; used 85 ",
  "replicates for SuSiE-inf after excluding nonconverged runs: ",
  paste(excluded_nonconverged_inf_reps, collapse = ", ")
)
if (nzchar(summary_input)) {
  message("Read aggregate snapshot ", normalizePath(summary_input))
} else {
  message("Wrote ", normalizePath(summary_file))
}
