#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
repo <- normalizePath(file.path(script_dir,"../../../.."))
out <- file.path(script_dir,"summary")
methods <- c("SuSiE","susieLMM","RNA Fingerprinting")
colors <- c("SuSiE"="#e66101","susieLMM"="#1f78b4","RNA Fingerprinting"="#1b9e77")
summary <- read.csv(file.path(out,"operating_points.csv"))
summary$method <- factor(summary$method,levels=methods)
summary <- summary[order(summary$method,summary$budget),]
defaults <- summary[summary$budget<0,]
size_distribution <- read.csv(file.path(out,"credible_set_size_distribution.csv"))
size_distribution$method <- factor(size_distribution$method,levels=methods)
size_distribution <- size_distribution[order(size_distribution$method,size_distribution$size),]

# Curves use thresholds chosen in disjoint calibration folds. No test-outcome
# optimization or interpolation to a desired false-positive rate is performed.
base <- theme_classic(base_size=15)+theme(legend.position="bottom",legend.title=element_blank(),
  plot.title=element_text(face="bold",size=14),axis.title=element_text(size=13),
  axis.text=element_text(size=12))
lab <- c("SuSiE"="SuSiE","susieLMM"="susieLMM","RNA Fingerprinting"="RNA\nFingerprinting")
p_a <- ggplot(defaults,aes(method,ntc_rate,fill=method))+geom_col(width=.65)+
  geom_text(aes(label=sprintf("%.1f%%\n%d / %d",100*ntc_rate,ntc_assigned,ntc_n)),vjust=-.35,size=3.8)+
  scale_fill_manual(values=colors)+scale_x_discrete(labels=lab)+
  scale_y_continuous(labels=scales::percent,expand=expansion(mult=c(0,.25)))+
  labs(x=NULL,y="NTCs with any credible set",title="Default NTC assignment rate")+base+guides(fill="none")
p_b <- ggplot(defaults,aes(method,recovery,fill=method))+geom_col(width=.65)+
  geom_text(aes(label=sprintf("%.1f%%\n%d / %d",100*recovery,recovered,positive_n)),vjust=-.35,size=3.8)+
  scale_fill_manual(values=colors)+scale_x_discrete(labels=lab)+
  scale_y_continuous(labels=scales::percent,expand=expansion(mult=c(0,.25)))+
  labs(x=NULL,y="Known-target recovery",title="Default known-target recovery")+base+guides(fill="none")
curve <- summary[summary$budget>=0,]
points <- curve[round(curve$budget,4) %in% c(.01,.02,.05,.10),]
p_c <- ggplot(curve,aes(ntc_rate,recovery,color=method,group=method))+
  geom_path(linewidth=.8)+geom_point(data=points,size=1.8,show.legend=FALSE)+
  geom_point(data=defaults,shape=8,size=3,show.legend=FALSE)+scale_color_manual(values=colors,breaks=methods)+
  scale_x_continuous(labels=scales::percent,limits=c(0,NA))+
  scale_y_continuous(labels=scales::percent,limits=c(0,NA))+
  labs(x="Held-out NTC assignment rate",y="Known-target recovery",title="Independently calibrated thresholds",
       subtitle="Stars mark default outputs")+base
p_d <- ggplot(size_distribution,aes(size,cumulative,color=method))+geom_step(linewidth=.8)+
  scale_color_manual(values=colors,breaks=methods)+scale_x_log10(breaks=c(1,2,5,10,20,50,100,200,500,1000))+
  scale_y_continuous(labels=scales::percent,limits=c(0,1))+
  labs(x="Genes per returned set (log scale)",y="Fraction of returned sets",title="Returned set sizes in positive cells")+base+guides(color="none")
fig <- ((p_a|p_b)/(p_c|p_d))+plot_layout(guides="collect")+
  plot_annotation(tag_levels="A",theme=theme(plot.tag=element_text(face="bold",size=19))) & theme(legend.position="bottom")
# This candidate comparison has not been adopted for the manuscript.
# Preserve the active Figure5 files when regenerating exploratory results.
for(name in "Figure5_three_method_crossvalidated") {
  ggsave(file.path(repo,"inst/manuscript/figures",paste0(name,".pdf")),fig,width=10,height=8.2,device=cairo_pdf)
  ggsave(file.path(repo,"inst/manuscript/figures",paste0(name,".png")),fig,width=10,height=8.2,dpi=220,bg="white")
}
