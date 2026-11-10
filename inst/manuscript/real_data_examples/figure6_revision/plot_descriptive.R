#!/usr/bin/env Rscript
# Preserve the original descriptive endpoints using the adopted mean-centered fits.
stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
args <- commandArgs(TRUE); stopifnot(length(args) == 2L)
root <- args[1]; figures <- args[2]
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
dat <- read.csv(file.path(root, "summary/mappings.csv"), check.names=FALSE,
                stringsAsFactors=FALSE, na.strings=NULL)
stopifnot(nrow(dat)==752, !anyDuplicated(dat$response_name))
labels <- c(susie_mean="SuSiE", lmm_mean="susieLMM", susie_pc="PC-SuSiE",
            "RNA Fingerprinting (official)"="RNA Fingerprinting")
colors <- c(SuSiE="#D55E00", susieLMM="#0072B2", "PC-SuSiE"="#8C6BB1",
            "RNA Fingerprinting"="#009E73")
doses <- c(10,100,1000,10000)
stopifnot(all(table(dat[["Dose (nM)"]])==188))
outcome <- ifelse(dat$lmm_mean=="" & dat$susie_mean=="", "No discovery",
  ifelse(dat$lmm_mean=="", "SuSiE only", ifelse(dat$susie_mean=="", "susieLMM only",
  ifelse(dat$lmm_mean==dat$susie_mean, "Same credible sets", "Different credible sets"))))
levels_out <- c("No discovery", "Same credible sets", "Different credible sets", "SuSiE only", "susieLMM only")
tab <- as.data.frame(table(dose=factor(dat[["Dose (nM)"]], doses),
                           outcome=factor(outcome, levels_out)))
names(tab)[3] <- "n"; tab$fraction <- tab$n/188
write.csv(tab,file.path(root,"summary/descriptive_outcomes_by_dose.csv"),row.names=FALSE)
disagree <- do.call(rbind,lapply(doses,function(d) {
  idx <- dat[["Dose (nM)"]]==d
  n <- sum(outcome[idx] %in% c("Different credible sets","SuSiE only","susieLMM only"))
  data.frame(dose=d,n=n,fraction=n/188)
}))
write.csv(disagree,file.path(root,"summary/descriptive_disagreement.csv"),row.names=FALSE)
extract_genes <- function(x) unique(regmatches(x,gregexpr("[A-Za-z0-9.-]+",x))[[1]])
hdac_annotated <- vapply(strsplit(dat$target, ",", fixed=TRUE),
                         function(x) "HDAC" %in% toupper(trimws(x)), TRUE)
fixed_genes <- c("TRA2B","POLRMT","TSEN2","ATRIP","MRPS14","BAP1","SUDS3","BCR")
counts <- do.call(rbind,lapply(names(labels),function(m) {
  sets <- lapply(dat[[m]],extract_genes)
  do.call(rbind,lapply(fixed_genes,function(g) {
    hit <- vapply(sets,function(s)g %in% s,TRUE)
    data.frame(method=m,model=labels[m],gene=g,n_conditions=sum(hit),
      n_hdac_conditions=sum(hit & hdac_annotated),
      n_compounds=length(unique(dat$Drug[hit])),
      n_pathway_labels=length(unique(dat$pathway[hit & nzchar(dat$pathway)])))
  }))
}))
write.csv(counts,file.path(root,"summary/descriptive_recurrent_genes.csv"),row.names=FALSE)
theme_set(theme_classic(base_size=11)+theme(legend.position="bottom",
  legend.title=element_blank(), plot.title=element_text(face="bold"),
  plot.subtitle=element_text(size=9), plot.margin=margin(8,10,8,8)))
# Update the existing five-drug supplementary PIP illustration as well.
targets <- c("Dasatinib"="BCR","Bosutinib (SKI-606)"="BCR","Nilotinib (AMN-107)"="BCR",
             "Flavopiridol HCl"="CDK9","GSK-LSD1 2HCl"="KDM1A")
idx <- which(trimws(dat$Drug) %in% names(targets)); stopifnot(length(idx)==20)
pips <- do.call(rbind,lapply(idx,function(i) {
  path <- file.path(root,"results",sprintf("fit_%04d.rds",i))
  if(!file.exists(path)) path <- file.path(root,"pilot",sprintf("fit_%04d.rds",i))
  fit <- readRDS(path); stopifnot(fit$response==dat$response_name[i])
  g <- targets[trimws(dat$Drug[i])]
  do.call(rbind,lapply(c("susie_mean","lmm_mean"),function(m) {
    pip <- unname(fit$models[[m]]$pip[g]); stopifnot(length(pip)==1,is.finite(pip))
    data.frame(drug=trimws(dat$Drug[i]),gene=unname(g),dose=dat[["Dose (nM)"]][i],
               model=labels[m],pip=pip)
  }))
}))
write.csv(pips,file.path(root,"summary/descriptive_five_drug_pips.csv"),row.names=FALSE)
pips$panel <- paste(pips$drug,pips$gene,sep=" / ")
pips$dose <- factor(pips$dose,doses)
p_c <- ggplot(pips,aes(dose,pip,color=model,group=model))+geom_line()+geom_point(size=2)+
  facet_wrap(~panel,ncol=2)+scale_color_manual(values=colors)+
  scale_y_continuous(limits=c(0,1))+labs(x="Dose (nM)",y="Posterior inclusion probability")
ggsave(file.path(figures,"chemical_5drugs_mean_centered.pdf"),p_c,width=9,height=7)
ggsave(file.path(figures,"chemical_5drugs_mean_centered.png"),p_c,width=9,height=7,dpi=180)
print(disagree);print(counts);print(pips)
