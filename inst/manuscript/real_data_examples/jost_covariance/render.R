# Re-render saved summaries only; no model fitting or result modification.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
root <- Sys.getenv("JOST_COVARIANCE_ROOT")
stopifnot(nzchar(root),dir.exists(root))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
ntc <- read.csv(file.path(root,"summary/paired_ntc_summary.csv"))
topk <- read.csv(file.path(root,"summary/top_k_accuracy.csv"))
stopifnot(nrow(ntc)==2110L,!anyDuplicated(ntc$cell_name))
methods <- c("SuSiE","susieLMM (correlation)","susieLMM (covariance)")
values <- list(ntc$max_pip_susie,ntc$max_pip_correlation,ntc$max_pip)
stopifnot(all(vapply(values,function(x) all(is.finite(x)&x>=0&x<=1),logical(1))))
# Optional audit against the exact cell-level maxima used by the old figure.
metrics_reference <- Sys.getenv("JOST_METRICS_REFERENCE")
if(nzchar(metrics_reference)) {
  old <- readRDS(metrics_reference)
  ids <- match(ntc$cell_name,old$cell_names)
  stopifnot(!anyNA(ids),max(abs(values[[1]]-old$metric_S[ids,"maximum"]))<1e-12,
            max(abs(values[[2]]-old$metric_M[ids,"maximum"]))<1e-8)
  message("Verified all 2,110 paired baseline maxima against original figure inputs.")
}
# Match the original Figure 5: reflected Gaussian KDE, common bandwidth 0.02.
reflected_density <- function(x) {
  d <- density(c(-x,x,2-x),bw=.02,from=0,to=1,n=4096L,cut=0)
  data.frame(pip=d$x,density=pmax(3*d$y,0))
}
long <- do.call(rbind,lapply(seq_along(methods),function(i)
  cbind(Method=methods[i],reflected_density(values[[i]]))))
reference <- Sys.getenv("JOST_DENSITY_REFERENCE")
if (nzchar(reference)) {
  old <- read.csv(reference)
  for (i in 1:2) {
    expected <- old[old$method==c("SuSiE","susieLMM")[i],]
    actual <- long[long$Method==methods[i],]
    stopifnot(nrow(expected)==nrow(actual),
              max(abs(expected$pip-actual$pip))<1e-12,
              max(abs(expected$density-actual$density))<1e-8)
    message(methods[i], " maximum density difference from original figure: ",
            max(abs(expected$density-actual$density)))
  }
}
colors <- c("SuSiE"="#d95f02","susieLMM (correlation)"="#8C6BB1",
            "susieLMM (covariance)"="#1f78b4","Random"="gray50")
theme_set(theme_classic(base_size=12)+theme(legend.title=element_blank(),legend.position="bottom"))
for(comparison in c(FALSE,TRUE)) {
  selected <- if(comparison) methods else methods[c(1,3)]
  labels <- setNames(names(colors),names(colors))
  if (!comparison) labels["susieLMM (covariance)"] <- "susieLMM"
  a <- ggplot(subset(long,Method %in% selected),aes(pip,density,color=Method))+
    geom_line(linewidth=.8)+
    scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2))+
    scale_color_manual(values=colors,labels=labels)+
    labs(x="Maximum PIP in held-out NTCs",y="Density")
  b <- ggplot(subset(topk,Method %in% c(selected,"Random")),aes(K,Accuracy,color=Method))+
    geom_line(aes(linetype=Method),linewidth=.85)+
    scale_color_manual(values=colors,labels=labels)+
    scale_linetype_manual(values=setNames(c(rep("solid",3),"dashed"),names(colors)),labels=labels)+
    scale_y_continuous(labels=scales::label_percent(accuracy=1))+
    labs(x="Rank (K)",y="Cells with known target in Top K")
  figure <- (a | b)+plot_annotation(tag_levels="A") & theme(plot.tag=element_text(face="bold",size=16))
  stem <- if(comparison) "Figure5_covariance_comparison" else "Figure5_covariance_candidate"
  for(ext in c("pdf","png")) {
    path <- file.path(root,"figures",paste0(stem,Sys.getenv("JOST_FIGURE_SUFFIX"),".",ext))
    if(file.exists(path)) stop("Refusing to overwrite figure: ",path)
    ggsave(path,figure,width=11.5,height=5.2,dpi=220)
  }
}
