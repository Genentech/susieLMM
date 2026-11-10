stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);root<-args[1];figure_dir<-args[2]
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
out<-file.path(root,"covariance_comparison","summary")
tab<-read.csv(file.path(out,"target_retrieval.csv"))
validation<-read.csv(file.path(out,"empirical_validation_calibrated_summary.csv"))
boot<-read.csv(file.path(out,"paired_compound_bootstrap.csv"))
labels<-c(susie_mean="SuSiE",lmm_mean="susieLMM (correlation)",
          lmm_mean_covariance="susieLMM (covariance)",susie_pc="PC-SuSiE",
          "RNA Fingerprinting (official)"="RNA Fingerprinting")
colors<-c(SuSiE="#D55E00","susieLMM (correlation)"="#0072B2",
          "susieLMM (covariance)"="#CC79A7","PC-SuSiE"="#8C6BB1",
          "RNA Fingerprinting"="#009E73")
theme_set(theme_classic(base_size=11)+theme(legend.position="bottom",
  legend.title=element_blank(),plot.title=element_text(face="bold",size=12),
  plot.subtitle=element_text(size=9,color="#444444"),plot.margin=margin(8,10,8,8)))
variance<-data.frame(variance=readRDS(file.path(root,"control_gene_variance.rds")))
p_a<-ggplot(variance,aes(variance))+geom_histogram(bins=60,fill="#8295A5",color="white",linewidth=.1)+
  geom_vline(xintercept=1,linetype="dashed",color="#555555")+
  labs(x="Variance across DMSO control cells",y="Number of genes",
       title="Control variances differ across genes",
       subtitle="7,720 genes; correlation matrices impose a constant diagonal")
overall<-tab[tab$dose=="all" & tab$method%in%names(labels),]
overall$model<-factor(labels[overall$method],levels=rev(names(colors)))
p_b<-ggplot(overall,aes(average_precision,model,color=model))+
  geom_point(size=3.5)+
  geom_text(aes(label=sprintf("%.1f%% (%d compounds)",100*average_precision,drugs_mapped)),
            hjust=-.12,size=3,show.legend=FALSE)+
  scale_color_manual(values=colors,guide="none")+
  scale_x_continuous(labels=scales::label_percent(accuracy=1),expand=expansion(mult=c(.1,1)))+
  labs(x="Target-pair average precision",y=NULL,title="Effect on real drug-screen retrieval",
       subtitle="Same mean-centered responses and dictionary")
validation$method[validation$method=="susieLMM"]<-"susieLMM (correlation)"
validation<-validation[validation$method%in%names(colors),]
signal<-validation[validation$snr>0,]
signal$snr<-factor(signal$snr,levels=c(.01,.05))
signal$method<-factor(signal$method,levels=names(colors))
p_c<-ggplot(signal,aes(snr,power,color=method,group=method))+
  geom_line(position=position_dodge(.22),linewidth=.8)+
  geom_point(position=position_dodge(.22),size=2.7)+
  scale_color_manual(values=colors,guide=guide_legend(nrow=2,byrow=TRUE))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,1))+
  labs(x="Injected signal / noise variance",y="Causal fingerprints recovered",
       title="Recovery in the weak-signal regime",
       subtitle="50 paired seeds per level; null-calibrated evidence thresholds")
delta<-boot[boot$method=="lmm_mean_covariance" & boot$metric=="average_precision",]
delta$comparison<-factor(paste0("vs ",labels[delta$comparator]),
                         levels=rev(paste0("vs ",labels[c("susie_mean","lmm_mean","susie_pc","RNA Fingerprinting (official)")])) )
p_d<-ggplot(delta,aes(difference,comparison))+
  geom_vline(xintercept=0,linetype="dashed",color="#888888")+
  geom_errorbar(aes(xmin=simultaneous_lower,xmax=simultaneous_upper),orientation="y",width=.15,
                color=colors["susieLMM (covariance)"],linewidth=.8)+
  geom_point(color=colors["susieLMM (covariance)"],size=3)+
  scale_x_continuous(labels=function(x)sprintf("%+.0f",100*x))+
  labs(x="Covariance-LMM AP difference (percentage points)",y=NULL,
       title="Uncertainty in the covariance comparison",
       subtitle="95% simultaneous bootstrap intervals across four comparisons")
null<-validation[validation$snr==0,]
null_text<-paste(sprintf("%s: %d/50",null$method,round(50*null$null_or_signal_call_rate)),collapse="; ")
fig<-(p_a+p_b)/(p_c+p_d)+plot_layout(guides="collect")+
  plot_annotation(tag_levels="A",caption=paste(
    "Null queries with any retained credible set:",null_text,
    "\nCovariance uses cov.shrink; correlation uses cor.shrink. Semi-synthetic validation shares SCT normalization.",
    "\nThe covariance extension is exploratory; annotation agreement does not establish drug-gene mechanisms.")) &
  theme(legend.position="bottom",plot.tag=element_text(face="bold",size=16))
ggsave(file.path(figure_dir,"Figure6_covariance_sensitivity.pdf"),fig,width=12,height=9)
ggsave(file.path(figure_dir,"Figure6_covariance_sensitivity.png"),fig,width=12,height=9,dpi=220)
