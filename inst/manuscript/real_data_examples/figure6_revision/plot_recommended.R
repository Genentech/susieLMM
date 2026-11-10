#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(2L,3L))
covariance_mode<-length(args)==3L
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ggrepel)})
root<-args[1];figure_dir<-args[2]
tab<-read.csv(file.path(root,"summary/target_retrieval.csv"))
curves<-read.csv(file.path(root,"summary/target_pr_curves.csv"))
boot<-read.csv(file.path(root,"summary/paired_compound_bootstrap.csv"))
labels<-c(susie_mean="SuSiE",lmm_mean="susieLMM",susie_pc="PC-SuSiE",
          "RNA Fingerprinting (official)"="RNA Fingerprinting")
colors<-c(SuSiE="#D55E00",susieLMM="#0072B2","PC-SuSiE"="#8C6BB1",
          "RNA Fingerprinting"="#009E73")
if(covariance_mode) {
  labels["lmm_mean"]<-"susieLMM (correlation)"
  labels<-c(labels,lmm_mean_covariance="susieLMM (covariance)")
  names(colors)[names(colors)=="susieLMM"]<-"susieLMM (correlation)"
  colors<-c(colors,"susieLMM (covariance)"="#CC79A7")
}
focal<-if(covariance_mode)"lmm_mean_covariance" else "lmm_mean"
focal_color<-colors[labels[focal]]
tab<-tab[tab$method%in%names(labels),]
tab$model<-factor(labels[tab$method],levels=names(colors))
theme_set(theme_classic(base_size=11)+theme(
  legend.position="bottom",legend.title=element_blank(),
  plot.title=element_text(size=12,face="bold"),
  plot.subtitle=element_text(size=9,color="#444444"),
  plot.margin=margin(8,10,8,8)))
overall<-tab[tab$dose=="all",]
overall$label<-sprintf("%s\n%d compounds · AP %.1f%%",overall$model,
                       overall$drugs_mapped,100*overall$average_precision)
p_a<-ggplot(overall,aes(recall,precision,color=model))+
  geom_hline(yintercept=979/17578,linetype="dashed",color="#999999")+
  geom_point(size=3.5)+
  geom_text_repel(aes(label=label),seed=22,size=3.1,box.padding=.6,
                  min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)+
  scale_color_manual(values=colors,guide="none")+
  scale_x_continuous(labels=scales::label_percent(accuracy=1),limits=c(.05,.38))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,.65))+
  labs(x="Target-pair recall",y="Target-pair precision",title="Annotation agreement and coverage",
       subtitle="All positive-overlap pairs; dashed line: annotation prevalence")
curves<-curves[curves$method%in%names(labels),]
curves$model<-factor(labels[curves$method],levels=names(colors))
p_b<-ggplot(curves,aes(recall,precision,color=model,group=model))+
  geom_hline(yintercept=979/17578,linetype="dashed",color="#999999")+
  geom_path(linewidth=.7,alpha=.85)+
  scale_color_manual(values=colors,guide="none")+
  scale_x_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,.32))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,1))+
  labs(x="Target-pair recall",y="Target-pair precision",title="Ranking predicted relationships",
       subtitle="Positive-score portion of the Jaccard ranking")
dose<-tab[tab$dose!="all",]
dose$dose<-factor(dose$dose,levels=c("10","100","1000","10000"))
p_c<-ggplot(dose,aes(dose,average_precision,color=model,group=model))+
  geom_hline(yintercept=979/17578,linetype="dashed",color="#999999")+
  geom_line(linewidth=.8)+geom_point(size=2.5)+
  scale_color_manual(values=colors,guide=guide_legend(nrow=if(covariance_mode)2 else 1,byrow=TRUE))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1))+
  labs(x="Dose (nM)",y="Target-pair average precision",title="Agreement across doses",
       subtitle="Same 188-compound evaluation universe at every dose")
delta<-boot[boot$method==focal & boot$metric=="average_precision",]
delta$comparison<-factor(paste0("vs ",labels[delta$comparator]),
                         levels=rev(paste0("vs ",labels[c("susie_mean","lmm_mean","susie_pc","RNA Fingerprinting (official)")])))
delta$lower<-if(covariance_mode)delta$simultaneous_lower else delta$bootstrap_p025
delta$upper<-if(covariance_mode)delta$simultaneous_upper else delta$bootstrap_p975
p_d<-ggplot(delta,aes(difference,comparison))+
  geom_vline(xintercept=0,linetype="dashed",color="#999999")+
  geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",width=.15,
                color=focal_color,linewidth=.8)+
  geom_point(color=focal_color,size=3)+
  scale_x_continuous(labels=function(x)sprintf("%+.0f",100*x))+
  labs(x="AP difference (percentage points)",y=NULL,
       title="Uncertainty in AP differences",
       subtitle=if(covariance_mode)"95% simultaneous intervals; four covariance-LMM comparisons" else
         "Paired compound bootstrap; 1,000 resamples; 95% intervals")
fig<-(p_a+p_b)/(p_c+p_d)+plot_layout(guides="collect")+
  plot_annotation(tag_levels="A",caption=paste(
    "SuSiE and susieLMM use DMSO-mean-centered responses; PC-SuSiE also removes 30 control PCs from the response.",
    paste0("D: ",labels[focal]," minus each comparator. AP includes zero-score ties; annotations do not establish drug-gene mechanisms."),sep="\n")) &
  theme(legend.position="bottom",plot.tag=element_text(face="bold",size=16))
stem<-if(covariance_mode)"Figure6_revision_covariance_comparison" else "Figure6_revision_recommended"
ggsave(file.path(figure_dir,paste0(stem,".pdf")),fig,width=11.5,height=8.5)
ggsave(file.path(figure_dir,paste0(stem,".png")),fig,width=11.5,height=8.5,dpi=220)
