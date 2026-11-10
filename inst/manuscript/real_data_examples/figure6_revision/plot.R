#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(2L,3L))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
root<-args[1];figure_dir<-args[2]
real<-read.csv(file.path(root,"summary/target_retrieval.csv"))
colors<-c("SuSiE"="#D55E00","PC-SuSiE"="#8C6BB1","RNA Fingerprinting"="#009E73",
          "susieLMM"="#0072B2","susieLMM (unshrunk)"="#222222")
theme_set(theme_classic(base_size=11)+theme(legend.position="bottom",
  plot.title=element_text(face="bold",size=12),plot.subtitle=element_text(size=9,color="#444444"),
  axis.title=element_text(size=11),legend.title=element_blank(),
  plot.margin=margin(8,12,8,8)))
all<-real[real$dose=="all",]
label_method<-c(susie_raw_scaled="SuSiE (original scaling)",susie_raw_unscaled="SuSiE",
  lmm_raw="susieLMM",susie_mean="SuSiE",lmm_mean="susieLMM",susie_pc="PC-SuSiE",
  "RNA Fingerprinting (official)"="RNA Fingerprinting",lmm_mean_unshrunk="susieLMM (unshrunk)")
ab<-all[all$method%in%c("susie_raw_unscaled","lmm_raw","susie_mean","lmm_mean"),]
ab$model<-label_method[ab$method]
ab$baseline<-factor(ifelse(grepl("mean",ab$method),"DMSO mean\nsubtracted","Original\nresponse"),
                    levels=c("Original\nresponse","DMSO mean\nsubtracted"))
ref_ap<-all$average_precision[all$method=="RNA Fingerprinting (official)"]
p_a<-ggplot(ab,aes(baseline,average_precision,color=model,group=model))+
  geom_hline(yintercept=ref_ap,color=colors["RNA Fingerprinting"],linetype="dashed",linewidth=.55)+
  geom_line(linewidth=.8)+geom_point(size=2.7)+
  geom_text(aes(label=sprintf("%.1f%%",100*average_precision)),vjust=-.7,size=3,show.legend=FALSE)+
  scale_color_manual(values=colors,guide="none")+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),expand=expansion(mult=c(.05,.18)))+
  labs(x=NULL,y="Target-pair average precision",title="Effect of control-mean subtraction",
       subtitle="Matched dictionary scaling; dashed line: released RNA Fingerprinting")
main<-all[all$method%in%c("susie_mean","lmm_mean","susie_pc","lmm_mean_unshrunk","RNA Fingerprinting (official)"),]
main$model<-label_method[main$method]
p_b<-ggplot(main,aes(recall,precision,color=model))+
  geom_hline(yintercept=979/17578,linetype="dashed",color="#888888",linewidth=.5)+
  geom_point(aes(size=drugs_mapped),alpha=.9)+
  ggrepel::geom_text_repel(aes(label=paste0(model,"\n",drugs_mapped," compounds")),
    size=3,seed=1,box.padding=.45,min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)+
  scale_size_continuous(range=c(3,6),guide="none")+
  scale_color_manual(values=colors,guide="none")+
  scale_x_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,NA),expand=expansion(mult=c(.03,.15)))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,1))+
  labs(x="Target-pair recall",y="Target-pair precision",title="Pharmacological agreement",
       subtitle="188 compounds; SuSiE and susieLMM use DMSO-mean-centered responses")
real_figure<-p_a+p_b+plot_annotation(tag_levels="A")
ggsave(file.path(figure_dir,"Figure6_revision_real_data.pdf"),real_figure,width=11.5,height=4.5)
ggsave(file.path(figure_dir,"Figure6_revision_real_data.png"),real_figure,width=11.5,height=4.5,dpi=220)
if(length(args)==3L) quit(save="no")
default_validation<-read.csv(file.path(root,"summary/empirical_validation_summary.csv"))
validation<-read.csv(file.path(root,"summary/empirical_validation_calibrated_summary.csv"))
null<-validation[validation$snr==0,]
null$model<-factor(null$method,levels=names(colors))
p<-null$null_or_signal_call_rate;n<-null$n
null$label<-paste0(round(p*n),"/",n)
p_c<-ggplot(null,aes(model,null_or_signal_call_rate,fill=model))+
  geom_hline(yintercept=.05,linetype="dashed",color="#888888")+
  geom_col(width=.62,alpha=.9)+geom_text(aes(label=label),vjust=-.5,size=3)+
  scale_fill_manual(values=colors,guide="none")+
  scale_x_discrete(labels=c("SuSiE"="SuSiE","PC-SuSiE"="PC-SuSiE",
                           "RNA Fingerprinting"="RNA\nFingerprinting","susieLMM"="susieLMM",
                           "susieLMM (unshrunk)"="susieLMM\n(unshrunk)"))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,max(.12,1.15*max(p))))+
  labs(x=NULL,y="Queries with any credible set",title="Null calls on held-out DMSO backgrounds",
       subtitle="5-fold evidence calibration; dashed line: 5% target")
signal<-validation[validation$snr>0,]
signal$snr<-factor(signal$snr,levels=c(.01,.05,.25,1,4))
p_d<-ggplot(signal,aes(snr,power,color=method,group=method))+
  geom_line(linewidth=.8)+geom_point(size=2.5)+
  scale_color_manual(values=colors)+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,1))+
  labs(x="Injected signal / noise variance",y="Causal fingerprints recovered",
       title="Recovery of known injected signals",
       subtitle="Calibrated thresholds; three causal fingerprints; 50 paired seeds")
combined<-(p_a+p_b)/(p_c+p_d)+plot_layout(guides="collect")+
  plot_annotation(tag_levels="A",caption=paste(
    "A–B: observed sci-Plex drug responses. C–D: semi-synthetic validation conditional on held-out control cells.",
    "Reference uncertainty is included in the injected signals. All methods share SCT normalization.",sep="\n")) &
  theme(legend.position="bottom",plot.tag=element_text(face="bold",size=16))
ggsave(file.path(figure_dir,"Figure6_revision_candidate.pdf"),combined,width=11.5,height=8.8)
ggsave(file.path(figure_dir,"Figure6_revision_candidate.png"),combined,width=11.5,height=8.8,dpi=220)

# All methods/doses and both signal metrics remain available as supplementary diagnostics.
signal_default<-default_validation[default_validation$snr>0,]
signal_default$snr<-factor(signal_default$snr,levels=c(.01,.05,.25,1,4))
signal_long<-rbind(data.frame(signal_default,metric="Recovery",value=signal_default$power,se=signal_default$power_se),
                   data.frame(signal_default,metric="False credible-set fraction",value=signal_default$fdr,se=signal_default$fdr_se))
p_validation<-ggplot(signal_long,aes(snr,value,color=method,group=method))+
  geom_line()+geom_point()+geom_errorbar(aes(ymin=pmax(0,value-1.96*se),ymax=pmin(1,value+1.96*se)),width=.1)+
  facet_wrap(~metric)+scale_color_manual(values=colors)+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,1))+
  labs(x="Injected signal / noise variance",y=NULL)
ggsave(file.path(figure_dir,"Figure6_revision_validation.pdf"),p_validation,width=9,height=4)
ggsave(file.path(figure_dir,"Figure6_revision_validation.png"),p_validation,width=9,height=4,dpi=220)

real$model<-label_method[real$method]
dose<-real[real$dose!="all" & real$method%in%c("susie_mean","lmm_mean","susie_pc","lmm_mean_unshrunk","RNA Fingerprinting (official)"),]
dose$dose<-factor(dose$dose,levels=c("10","100","1000","10000"))
p_dose<-ggplot(dose,aes(dose,average_precision,color=model,group=model))+
  geom_line()+geom_point()+scale_color_manual(values=colors)+
  scale_y_continuous(labels=scales::label_percent(accuracy=1))+
  labs(x="Dose (nM)",y="Target-pair average precision")
ggsave(file.path(figure_dir,"Figure6_revision_dose.pdf"),p_dose,width=6.8,height=4)
