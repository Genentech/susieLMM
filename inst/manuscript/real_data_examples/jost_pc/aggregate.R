source(file.path(Sys.getenv("JOST_PC_ROOT"),"code/common.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
chunks <- readRDS(file.path(assets,"chunks.rds"))
meta <- readRDS(file.path(assets,"cell_manifest.rds"))
rows <- lapply(chunks$task,function(i) {
  x <- readRDS(file.path(results,sprintf("chunk_%04d.rds",i)))
  stopifnot(nrow(x)==chunks$n_cells[chunks$task==i],all(x$task==i))
  x
})
tab <- do.call(rbind,rows);tab <- tab[order(tab$cell_index),]
meta <- meta[order(meta$cell_index),]
stopifnot(nrow(tab)==16135L,!anyDuplicated(tab$cell_index),
  identical(tab$cell_name,meta$cell_name),identical(tab$cell_index,meta$cell_index),
  identical(tab$role,meta$role),identical(tab$model_id,meta$model_id))
ntc <- tab[tab$role=="NTC",];pos <- tab[tab$role=="positive",]
stopifnot(nrow(ntc)==2110L,nrow(pos)==14025L,all(pos$rank %in% 1:4098))
out <- file.path(root,"summary")
stopifnot(!file.exists(file.path(out,"completed.rds")))
write.csv(tab,file.path(out,"cell_summary.csv"),row.names=FALSE)
diagnostics <- do.call(rbind,lapply(split(tab,tab$role),function(x)
  data.frame(role=x$role[1],n=nrow(x),converged=sum(x$converged),
    retried=sum(!x$initial_converged),with_warnings=sum(x$n_warnings>0))))
write.csv(diagnostics,file.path(out,"fit_diagnostics.csv"),row.names=FALSE)
print(diagnostics)
# Do not silently render incomplete or nonconverged results.
stopifnot(all(tab$converged))
baseline <- read.csv(file.path(root,"baseline/paired_ntc_summary.csv"))
stopifnot(identical(ntc$cell_name,baseline$cell_name),
          identical(ntc$cell_index,baseline$cell_index))
methods <- c("SuSiE","susieLMM","PC-SuSiE")
values <- list(baseline$max_pip_susie,baseline$max_pip,ntc$max_pip)
summary <- do.call(rbind,lapply(seq_along(methods),function(i)
  data.frame(method=methods[i],n=2110,mean_max_pip=mean(values[[i]]),
    median_max_pip=median(values[[i]]),fraction_max_pip_ge_0.95=mean(values[[i]]>=.95))))
write.csv(summary,file.path(out,"ntc_max_pip_summary.csv"),row.names=FALSE)
old_cs <- read.csv(file.path(root,"baseline/ntc_credible_set_comparison.csv"))
cs_summary <- data.frame(method=methods,n=2110,
  fraction_any_credible_set=c(old_cs$fraction_any_credible_set[
    match(c("SuSiE","susieLMM (covariance)"),old_cs$method)],mean(ntc$n_cs>0)))
write.csv(cs_summary,file.path(out,"ntc_credible_set_comparison.csv"),row.names=FALSE)
topk <- read.csv(file.path(root,"baseline/top_k_accuracy.csv"))
topk <- subset(topk,Method %in% c("SuSiE","susieLMM (covariance)","Random"))
topk$Method[topk$Method=="susieLMM (covariance)"] <- "susieLMM"
topk <- rbind(topk,data.frame(K=1:200,Method="PC-SuSiE",
  Accuracy=vapply(1:200,function(k) mean(pos$rank<=k),numeric(1)),n=nrow(pos)))
stopifnot(all(table(topk$Method)==200))
write.csv(topk,file.path(out,"top_k_accuracy.csv"),row.names=FALSE)
# Same bounded density and smoothing settings as the accepted two-method plot.
reflected_density <- function(x) {
  d <- density(c(-x,x,2-x),bw=.02,from=0,to=1,n=4096L,cut=0)
  data.frame(pip=d$x,density=pmax(3*d$y,0))
}
long <- do.call(rbind,lapply(seq_along(methods),function(i)
  cbind(Method=methods[i],reflected_density(values[[i]]))))
write.csv(long,file.path(out,"maximum_pip_density.csv"),row.names=FALSE)
colors <- c("SuSiE"="#d95f02","susieLMM"="#1f78b4","PC-SuSiE"="#1b9e77","Random"="gray50")
theme_set(theme_classic(base_size=12)+theme(legend.title=element_blank(),legend.position="bottom"))
a <- ggplot(long,aes(pip,density,color=Method))+geom_line(linewidth=.8)+
  scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2))+
  scale_color_manual(values=colors,breaks=methods)+
  labs(x="Maximum PIP in held-out NTCs",y="Density")
b <- ggplot(topk,aes(K,Accuracy,color=Method))+geom_line(aes(linetype=Method),linewidth=.85)+
  scale_color_manual(values=colors,breaks=c(methods,"Random"))+
  scale_linetype_manual(values=setNames(c(rep("solid",3),"dashed"),names(colors)),breaks=c(methods,"Random"))+
  scale_y_continuous(labels=scales::label_percent(accuracy=1))+
  labs(x="Rank (K)",y="Cells with known target in Top K")
figure <- (a | b)+plot_annotation(tag_levels="A") & theme(plot.tag=element_text(face="bold",size=16))
for(ext in c("pdf","png")) {
  path <- file.path(root,"figures",paste0("Figure5_three_methods_candidate.",ext))
  if(file.exists(path)) stop("Refusing to overwrite ",path)
  ggsave(path,figure,width=11.5,height=5.2,dpi=220)
}
save_new(list(completed=Sys.time(),diagnostics=diagnostics,session=sessionInfo()),
  file.path(out,"completed.rds"))
print(summary);print(cs_summary);print(subset(topk,K %in% c(1,200)))
