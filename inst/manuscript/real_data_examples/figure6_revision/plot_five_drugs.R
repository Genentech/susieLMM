#!/usr/bin/env Rscript
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(ggplot2))
pips <- read.csv(file.path(args[1], "summary/descriptive_five_drug_pips.csv"))
stopifnot(nrow(pips)==40L, all(is.finite(pips$pip)), all(pips$pip>=0 & pips$pip<=1))
figures <- args[2]
colors <- c(SuSiE="#D55E00", susieLMM="#0072B2", "PC-SuSiE"="#8C6BB1",
            "RNA Fingerprinting"="#009E73")
doses <- c(10,100,1000,10000)
theme_set(theme_classic(base_size=11)+theme(legend.position="bottom",
  legend.title=element_blank(), plot.title=element_text(face="bold"),
  plot.subtitle=element_text(size=9), plot.margin=margin(8,10,8,8)))
pips$panel <- paste(pips$drug,pips$gene,sep=" / ")
pips$dose <- factor(pips$dose,doses)
p_c <- ggplot(pips,aes(dose,pip,color=model,group=model))+geom_line()+geom_point(size=2)+
  facet_wrap(~panel,ncol=2)+scale_color_manual(values=colors)+
  scale_y_continuous(limits=c(0,1))+labs(x="Dose (nM)",y="Posterior inclusion probability")
ggsave(file.path(figures,"chemical_5drugs_mean_centered.pdf"),p_c,width=9,height=7)
ggsave(file.path(figures,"chemical_5drugs_mean_centered.png"),p_c,width=9,height=7,dpi=180)
