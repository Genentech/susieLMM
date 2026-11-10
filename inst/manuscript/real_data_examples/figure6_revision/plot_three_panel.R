#!/usr/bin/env Rscript
# Compose the adopted main figure from completed aggregate tables only.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args) == 2L)
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ggrepel)})
root<-args[1];figure_dir<-args[2]
tab<-read.csv(file.path(root,"summary/target_retrieval.csv"))
labels<-c(susie_mean="SuSiE",lmm_mean_covariance="susieLMM",susie_pc="PC-SuSiE",
          "RNA Fingerprinting (official)"="RNA Fingerprinting")
colors<-c(SuSiE="#D55E00",susieLMM="#0072B2","PC-SuSiE"="#8C6BB1",
          "RNA Fingerprinting"="#009E73")
tab<-tab[tab$method%in%names(labels),]
tab$model<-factor(labels[tab$method],levels=names(colors))
theme_set(theme_classic(base_size=11)+theme(
  legend.position="bottom",legend.title=element_blank(),
  plot.title=element_text(size=12,face="bold"),
  plot.margin=margin(8,10,8,8)))
overall<-tab[tab$dose=="all",]
stopifnot(nrow(overall)==4L, setequal(overall$method,names(labels)),
          all(overall$annotated_positive==979), all(overall$pairs==17578))
overall$label<-as.character(overall$model)
p_a<-ggplot(overall,aes(recall,precision,color=model))+
  geom_hline(yintercept=979/17578,linetype="dashed",color="#999999")+
  geom_point(size=3.5)+
  geom_text_repel(aes(label=label),seed=22,size=3.1,box.padding=.6,
                  min.segment.length=0,max.overlaps=Inf,show.legend=FALSE)+
  scale_color_manual(values=colors,guide="none")+
  scale_x_continuous(labels=scales::label_percent(accuracy=1),limits=c(.05,.38))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1),limits=c(0,.65))+
  labs(x="Target-pair recall",y="Target-pair precision")

outcomes <- read.csv(file.path(root, "summary/descriptive_outcomes_by_dose.csv"))
counts <- read.csv(file.path(root, "summary/descriptive_recurrent_genes.csv"))
stopifnot(nrow(outcomes)==20L, nrow(counts)==32L,
          setequal(counts$method,names(labels)),
          all(tapply(outcomes$n, outcomes$dose, sum)==188L),
          all(counts$n_conditions >= 0), all(counts$n_conditions <= 752))

outcomes$dose <- factor(outcomes$dose, levels=c(10,100,1000,10000))
outcomes$outcome <- factor(outcomes$outcome, levels=c("No discovery",
  "Same credible sets", "Different credible sets", "SuSiE only", "susieLMM only"))
p_outcome <- ggplot(subset(outcomes, outcome!="No discovery"),
                    aes(dose, fraction, fill=outcome)) +
  geom_col(position=position_dodge(width=.8), width=.7) +
  geom_text(aes(label=n), position=position_dodge(width=.8), vjust=-.4, size=3) +
  scale_fill_manual(values=c("Same credible sets"="#3a923a",
    "Different credible sets"="#7b3294", "SuSiE only"="#e66101",
    "susieLMM only"="#1f78b4")) +
  scale_y_continuous(labels=scales::label_percent(),
                     expand=expansion(mult=c(0,.14))) +
  guides(fill=guide_legend(nrow=2, byrow=TRUE)) +
  labs(x="Dose (nM)", y="Fraction of 188 compounds") +
  theme(legend.text=element_text(size=9), legend.key.size=grid::unit(.4,"cm"))
# BCR remains in the aggregate record and the drug-specific supplement.
# Its pooled recurrence mixes BCR-ABL inhibitor and other assignments.
fixed_genes <- c("TRA2B","POLRMT","TSEN2","ATRIP","MRPS14","BAP1","SUDS3")
counts <- subset(counts, gene %in% fixed_genes)
stopifnot(all(subset(counts, gene %in% c("BAP1","SUDS3"))$n_hdac_conditions ==
              subset(counts, gene %in% c("BAP1","SUDS3"))$n_conditions))
counts$gene <- factor(counts$gene, rev(append(fixed_genes,"",after=5)))
counts$model <- factor(counts$model, names(colors))
p_genes <- ggplot(counts, aes(n_conditions, gene, fill=model)) +
  geom_col(position=position_dodge(width=.8), width=.75) +
  scale_fill_manual(values=colors) +
  scale_y_discrete(drop=FALSE) +
  scale_x_continuous(breaks=c(0,20,40,60), expand=expansion(mult=c(0,.02))) +
  annotate("segment", x=69, xend=69, y=3.6, yend=8.4, linewidth=.55, color="#555555") +
  annotate("segment", x=67.8, xend=69, y=c(3.6,8.4), yend=c(3.6,8.4),
           linewidth=.55, color="#555555") +
  annotate("segment", x=69, xend=69, y=.6, yend=2.4, linewidth=.55, color="#555555") +
  annotate("segment", x=67.8, xend=69, y=c(.6,2.4), yend=c(.6,2.4),
           linewidth=.55, color="#555555") +
  annotate("text", x=71, y=6, label="Broad recurrence\nreduced", hjust=0,
           size=3.7, lineheight=1.1, color="#333333") +
  annotate("text", x=71, y=1.5, label="HDAC-associated\nmappings retained", hjust=0,
           size=3.7, lineheight=1.1, color="#333333") +
  coord_cartesian(xlim=c(0,70), clip="off") +
  labs(x="Drug-dose conditions with the gene in a returned set", y=NULL) +
  theme(axis.text.y=element_text(face="italic"),
        axis.ticks.y=element_blank(),
        plot.margin=margin(8,125,8,8))
main_fig <- (p_a + p_outcome) / p_genes +
  plot_layout(heights=c(1, 1.1)) + plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(face="bold", size=16))
for (stem in "Figure6") {
  ggsave(file.path(figure_dir, paste0(stem,".pdf")), main_fig, width=11.5, height=9)
  ggsave(file.path(figure_dir, paste0(stem,".png")), main_fig,
         width=11.5, height=9, dpi=220)
}
