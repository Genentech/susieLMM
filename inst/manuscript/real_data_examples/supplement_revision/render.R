#!/usr/bin/env Rscript
# Render supplementary figures from the saved, adopted covariance fits.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
repo <- normalizePath(args[1]); out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
figures <- file.path(repo, "inst/manuscript/figures")
suppressPackageStartupMessages({library(ComplexHeatmap); library(circlize); library(ggplot2)})
jost <- "/cv/scratch/u/chub9/susielmm/jost_covariance_20260928T205222Z_v2/assets/Sigma_06.rds"
chemical <- "/cv/scratch/u/chub9/susielmm/figure6_revision_20260911"
diagnostics <- list()
render_covariance <- function(Sigma, name, title, limit, source) {
  stopifnot(is.matrix(Sigma), nrow(Sigma)==ncol(Sigma),
            !is.null(rownames(Sigma)), abs(mean(diag(Sigma))-1)<1e-10)
  set.seed(42)
  genes <- sample(rownames(Sigma), 1500L)
  mat <- Sigma[genes, genes]
  stopifnot(all(is.finite(mat)), max(abs(mat-t(mat)))<1e-10)
  tree <- hclust(dist(mat), method="complete")
  off <- mat[upper.tri(mat)]
  diagnostics[[name]] <<- data.frame(figure=name, source=source,
    n_genes=nrow(Sigma), n_plotted=length(genes), mean_diagonal=mean(diag(Sigma)),
    min_diagonal=min(diag(Sigma)), max_diagonal=max(diag(Sigma)),
    display_limit=limit, fraction_off_diagonal_clipped=mean(abs(off)>limit),
    off_diagonal_q01=unname(quantile(off,.01)), off_diagonal_q99=unname(quantile(off,.99)))
  write.csv(data.frame(gene=genes), file.path(out,paste0(name,"_genes.csv")), row.names=FALSE)
  ht <- Heatmap(mat, name="Covariance", col=colorRamp2(c(-limit,0,limit),
      c("navy","white","firebrick3")),
    cluster_rows=tree, cluster_columns=tree, row_dend_reorder=FALSE,
    column_dend_reorder=FALSE, show_row_names=FALSE, show_column_names=FALSE,
    row_dend_width=grid::unit(5,"mm"), column_dend_height=grid::unit(5,"mm"),
    column_title=title, column_title_gp=grid::gpar(fontsize=13),
    use_raster=TRUE, raster_device="png", raster_quality=2,
    raster_resize_mat=FALSE, raster_by_magick=FALSE,
    heatmap_legend_param=list(at=c(-limit,0,limit)))
  pdf(file.path(figures,paste0(name,".pdf")),width=8,height=7.5)
  draw(ht); dev.off()
  png(file.path(figures,paste0(name,".png")),width=1600,height=1500,res=200)
  draw(ht); dev.off()
}
Sigma <- readRDS(jost)
render_covariance(Sigma,"gwps_covariance","Gene-gene covariance: Jost NTCs",.1,jost)
rm(Sigma); gc()
path <- file.path(chemical,"covariance_real_prepared.rds")
prepared <- readRDS(path)
render_covariance(prepared$Sigma,"chemical_covariance","Gene-gene covariance: sci-Plex DMSO controls",.02,path)
rm(prepared); gc()
write.csv(do.call(rbind,diagnostics),file.path(out,"heatmap_diagnostics.csv"),row.names=FALSE)

# Match every response and extract PIPs from the same fits used in Figure 6.
dat <- read.csv(file.path(chemical,"covariance_comparison/summary/mappings.csv"),
                check.names=FALSE,na.strings=NULL)
targets <- c("Dasatinib"="BCR","Bosutinib (SKI-606)"="BCR","Nilotinib (AMN-107)"="BCR",
             "Flavopiridol HCl"="CDK9","GSK-LSD1 2HCl"="KDM1A")
idx <- which(trimws(dat$Drug) %in% names(targets)); stopifnot(length(idx)==20L)
pips <- do.call(rbind,lapply(idx,function(i) {
  baseline_path <- file.path(chemical,"results",sprintf("fit_%04d.rds",i))
  if(!file.exists(baseline_path)) baseline_path <- file.path(chemical,"pilot",sprintf("fit_%04d.rds",i))
  baseline <- readRDS(baseline_path)
  covariance <- readRDS(file.path(chemical,"covariance_real_results",sprintf("fit_%04d.rds",i)))
  stopifnot(baseline$response==dat$response_name[i],covariance$response==dat$response_name[i],
            isTRUE(covariance$fit$converged),isTRUE(covariance$fit$outer_converged))
  g <- targets[trimws(dat$Drug[i])]
  data.frame(drug=trimws(dat$Drug[i]),gene=unname(g),dose=dat[["Dose (nM)"]][i],
    model=c("SuSiE","susieLMM"),
    pip=c(unname(baseline$models$susie_mean$pip[g]),unname(covariance$fit$pip[g])))
}))
stopifnot(nrow(pips)==40L,all(is.finite(pips$pip)),all(pips$pip>=0 & pips$pip<=1))
write.csv(pips,file.path(out,"five_drug_pips.csv"),row.names=FALSE)
print(pips)
pips$panel <- paste(pips$drug,pips$gene,sep=" / ")
pips$dose <- factor(pips$dose,c(10,100,1000,10000))
p <- ggplot(pips,aes(dose,pip,color=model,group=model))+geom_line()+geom_point(size=2)+
  facet_wrap(~panel,ncol=2)+scale_color_manual(values=c(SuSiE="#D55E00",susieLMM="#0072B2"))+
  scale_y_continuous(limits=c(0,1))+labs(x="Dose (nM)",y="Posterior inclusion probability")+
  theme_classic(base_size=11)+theme(legend.position="bottom",legend.title=element_blank())
ggsave(file.path(figures,"chemical_5drugs_covariance.pdf"),p,width=9,height=7)
ggsave(file.path(figures,"chemical_5drugs_covariance.png"),p,width=9,height=7,dpi=180)
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
