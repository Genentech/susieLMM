#!/usr/bin/env Rscript
# Secondary diagnostic motivated by the primary result's different set sizes.
# Keep only singleton sets, and recalibrate the NTC assignment threshold for
# this endpoint in the same disjoint calibration folds. No model is refitted.
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])))
source(file.path(script_dir,"common.R"))
suppressPackageStartupMessages(library(ggplot2))
records <- readRDS(file.path(root,"evaluation_records.rds"))
tab <- do.call(rbind,lapply(records,function(z) {
  one <- lengths(z$sets)==1L
  hit <- one & vapply(z$sets,function(x) z$true_gene %in% x,logical(1))
  data.frame(method=z$method,rotation=z$rotation,role=z$evaluation_role,target=z$true_gene,
    score=if(any(one)) max(z$lbf[one]) else -Inf,
    target_score=if(any(hit)) max(z$lbf[hit]) else -Inf)
}))
out <- file.path(script_dir,"summary")
methods <- c("SuSiE","susieLMM","RNA Fingerprinting")
budgets <- c(-1,0,seq(.005,.15,by=.005))
rows <- cuts <- list()
for(m in methods) for(b in budgets) {
  d <- tab[tab$method==m & tab$role!="calibration",]
  d$cut <- NA_real_
  for(r in 1:5) {
    cal <- tab$score[tab$method==m & tab$rotation==r & tab$role=="calibration"]
    cutoff <- if(b<0) -Inf else threshold_for(cal,b)
    d$cut[d$rotation==r] <- cutoff
    cuts[[length(cuts)+1L]] <- data.frame(method=m,rotation=r,budget=b,threshold=cutoff,
                                         calibration_rate=mean(cal>cutoff))
  }
  ntc <- d[d$role=="test_ntc",]; pos <- d[d$role=="positive",]
  stopifnot(nrow(ntc)==2110,nrow(pos)==14025)
  recovered <- pos$target_score>pos$cut
  rows[[length(rows)+1L]] <- data.frame(method=m,budget=b,ntc_n=nrow(ntc),
    ntc_assigned=sum(ntc$score>ntc$cut),ntc_rate=mean(ntc$score>ntc$cut),
    positive_n=nrow(pos),recovered=sum(recovered),recovery=mean(recovered),
    macro_recovery=mean(tapply(recovered,pos$target,mean)))
}
summary <- do.call(rbind,rows)
summary$method <- factor(summary$method,levels=methods)
write.csv(summary,file.path(out,"singleton_operating_points.csv"),row.names=FALSE)
write.csv(summary[summary$budget<0,],file.path(out,"singleton_default_summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,cuts),file.path(out,"singleton_calibration_thresholds.csv"),row.names=FALSE)
colors <- c("SuSiE"="#e66101","susieLMM"="#1f78b4","RNA Fingerprinting"="#1b9e77")
p <- ggplot(summary[summary$budget>=0,],aes(ntc_rate,recovery,color=method,group=method))+
  geom_path(linewidth=.9)+
  geom_point(data=summary[round(summary$budget,4) %in% c(.01,.02,.05,.10),],size=2,show.legend=FALSE)+
  geom_point(data=summary[summary$budget<0,],shape=8,size=3.5,show.legend=FALSE)+
  scale_color_manual(values=colors)+
  scale_x_continuous(labels=scales::percent,limits=c(0,NA))+
  scale_y_continuous(labels=scales::percent,limits=c(0,NA))+
  labs(x="Held-out NTCs with any singleton set",y="Known target recovered in a singleton set",
       title="Secondary analysis: singleton-set recovery",
       subtitle="Thresholds recalibrated for singleton assignments; stars mark defaults")+
  theme_classic(base_size=13)+theme(legend.position="bottom",legend.title=element_blank(),
    plot.title=element_text(face="bold"))
repo <- normalizePath(file.path(script_dir,"../../../.."))
for(ext in c("pdf","png")) {
  path <- file.path(repo,"inst/manuscript/figures",paste0("FigureS_Jost_singleton_recovery.",ext))
  if(ext=="pdf") ggsave(path,p,width=7.2,height=5.4,device=cairo_pdf)
  else ggsave(path,p,width=7.2,height=5.4,dpi=220,bg="white")
}
message("Secondary singleton-set summaries and figure written")
