script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(script_dir, "common.R"))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
meta <- readRDS(file.path(assets, "meta.rds"))
records <- lapply(meta$cell_index, function(i) readRDS(file.path(results, sprintf("cell_%05d.rds", i))))
stopifnot(length(records)==2110L, all(vapply(records, function(z) isTRUE(z$converged), logical(1))),
          identical(vapply(records, `[[`, character(1), "cell_name"), meta$cell_name))
new <- vapply(records, `[[`, numeric(1), "max_pip")
cv_paths <- list.files(file.path(crossfit_root, "output"), pattern="^result_chunk_[0-9]+\\.rds$", full.names=TRUE)
cv <- do.call(rbind, lapply(cv_paths, function(p) readRDS(p)$results))
cv <- cv[match(meta$cell_name, cv$cell_name), ]
stopifnot(identical(cv$cell_name, meta$cell_name), all(is.finite(cv$max_pip_susieLMM)))
historical <- read.csv(file.path(check_root, "historical_maxima.csv"))
old_s <- historical$max_pip[historical$method=="SuSiE"]
old_l <- historical$max_pip[historical$method=="susieLMM"]
stopifnot(length(old_s)==2110L, length(old_l)==2110L, all(is.finite(c(new, old_s, old_l))))
groups <- list("SuSiE: original"=old_s, "susieLMM: original all-NTC"=old_l,
               "susieLMM: rerun all-NTC"=new, "susieLMM: fivefold CV"=cv$max_pip_susieLMM)
summaries <- do.call(rbind, lapply(names(groups), function(name) {
  x <- groups[[name]]
  data.frame(method=name, n=length(x), mean=mean(x), median=median(x),
             fraction_below_005=mean(x<.05), fraction_above_05=mean(x>=.5),
             fraction_above_095=mean(x>=.95), fraction_above_099=mean(x>=.99))
}))
write.csv(summaries, file.path(summary_dir, "max_pip_summary.csv"), row.names=FALSE)
distances <- data.frame(comparison=c("all-NTC rerun versus original (unpaired distributions)",
                                      "all-NTC rerun versus CV (paired cells)"),
                        mean_difference=c(mean(new)-mean(old_l), mean(new-cv$max_pip_susieLMM)),
                        mean_absolute_difference=c(mean(abs(sort(new)-sort(old_l))), mean(abs(new-cv$max_pip_susieLMM))),
                        max_absolute_difference=c(max(abs(sort(new)-sort(old_l))), max(abs(new-cv$max_pip_susieLMM))))
write.csv(distances, file.path(summary_dir, "comparison_diagnostics.csv"), row.names=FALSE)
diagnostics <- data.frame(n=length(records), all_converged=TRUE,
                          n_retried=sum(vapply(records, `[[`, logical(1), "retried")),
                          n_with_warnings=sum(vapply(records, function(z) length(z$warnings)>0, logical(1))),
                          susieR_versions=paste(unique(vapply(records, `[[`, character(1), "susieR_version")), collapse=";"),
                          susieLMM_versions=paste(unique(vapply(records, `[[`, character(1), "susieLMM_version")), collapse=";"))
write.csv(diagnostics, file.path(summary_dir, "fit_diagnostics.csv"), row.names=FALSE)
atomic_save(list(records=records, cv=cv, original_distribution=historical), file.path(check_root, "combined.rds"))

long <- do.call(rbind, lapply(names(groups), function(name) data.frame(method=name, max_pip=groups[[name]])))
long$method <- factor(long$method, levels=names(groups))
colors <- setNames(c("#d95f02", "#74add1", "#1f78b4", "#7b3294"), names(groups))
labels <- c("SuSiE\noriginal", "susieLMM\noriginal all NTCs", "susieLMM\nrerun all NTCs", "susieLMM\nfivefold CV")
p <- ggplot(long, aes(method, max_pip, fill=method, color=method))+
  geom_violin(trim=FALSE, alpha=.3, color="black")+
  geom_point(size=.65, alpha=.25, position=position_jitter(width=.14, height=0, seed=20260912))+
  scale_fill_manual(values=colors)+scale_color_manual(values=colors)+
  scale_x_discrete(labels=labels)+scale_y_continuous(breaks=seq(0,1,.2))+
  coord_cartesian(ylim=c(-.14,1.15), expand=FALSE)+
  labs(x=NULL, y="Maximum PIP in NTCs", title="Reproduction of the original all-NTC analysis",
       subtitle="Original distributions recovered from the vector figure; rerun uses current code")+
  theme_classic(base_size=13)+theme(legend.position="none", plot.title=element_text(face="bold"))
paths <- file.path(repo, "inst/manuscript/figures", paste0("Figure5_all_ntc_reproduction.", c("pdf", "png")))
ggsave(paths[1], p, width=10, height=5, device=cairo_pdf)
ggsave(paths[2], p, width=10, height=5, dpi=200, bg="white")
print(summaries); print(distances); print(diagnostics)
