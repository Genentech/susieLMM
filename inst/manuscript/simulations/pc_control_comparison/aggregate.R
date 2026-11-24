stopifnot(nzchar(Sys.getenv("SLURM_JOB_ID")))
suppressPackageStartupMessages(library(ggplot2))
script_dir <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))))
figure_num <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(figure_num %in% c(2L,4L))
repo_root <- normalizePath(file.path(script_dir,"..","..","..",".."))
out <- file.path(dirname(script_dir),"results",paste0("figure",figure_num,"_pc_susie_30"))
files <- file.path(out,sprintf("pc_seed%03d.csv",1:100))
stopifnot(all(file.exists(files)))
pc <- do.call(rbind,lapply(files,read.csv))
condition <- if(figure_num==2L) "arch" else "n"
keys <- c(condition,"sigma_g2")
stopifnot(nrow(pc)==if(figure_num==2L) 1600L else 2000L,
  all(pc$converged),all(pc$baseline_reproduced),all(pc$susieR_version=="0.16.6"),
  !anyNA(pc[c("power","fdr")]),!anyDuplicated(pc[c("seed",keys)]))
extra <- do.call(rbind,lapply(split(pc,interaction(pc[keys],drop=TRUE)),function(d) {
  stopifnot(nrow(d)==100L,setequal(d$seed,1:100))
  rbind(cbind(d[1,keys,drop=FALSE],data.frame(method="PC-SuSiE (30 PCs)",
    metric="Power",n_replicates=100L,mean=mean(d$power),sd=sd(d$power))),
    cbind(d[1,keys,drop=FALSE],data.frame(method="PC-SuSiE (30 PCs)",
    metric="Empirical FDR",n_replicates=100L,mean=mean(d$fdr),sd=sd(d$fdr))))
}))
old <- read.csv(file.path(script_dir,paste0("original_summary",figure_num,".csv")))
if(figure_num==2L) {
  original <- rbind(
    data.frame(arch=old$arch,sigma_g2=old$sigma_g2,method=old$method,metric="Power",
      n_replicates=old$n_replicates,mean=old$mean_power,sd=old$sd_power),
    data.frame(arch=old$arch,sigma_g2=old$sigma_g2,method=old$method,metric="Empirical FDR",
      n_replicates=old$n_replicates,mean=old$mean_fdr,sd=old$sd_fdr))
} else original <- old[c(keys,"method","metric","n_replicates","mean","sd")]
cols <- c(keys,"method","metric","n_replicates","mean","sd")
d <- rbind(original[cols],extra[cols])
methods <- c("SuSiE","SuSiE-inf (MoM)","SuSiE-ash","susieLMM","PC-SuSiE (30 PCs)")
stopifnot(!anyNA(d),all(d$n_replicates==ifelse(figure_num==4L & d$method==methods[2],85L,100L)))
expected <- expand.grid(condition=if(figure_num==2L) c("Identity","Block","ER","AR1") else
  c(100,500,1000,5000,10000),sigma_g2=c(0.1,1,4,10),method=methods,
  metric=c("Power","Empirical FDR"),stringsAsFactors=FALSE)
names(expected)[1] <- condition
gridkey <- function(z) do.call(paste,c(z[c(keys,"method","metric")],sep="\r"))
stopifnot(nrow(d)==nrow(expected),!anyDuplicated(gridkey(d)),setequal(gridkey(d),gridkey(expected)))
d$lower <- pmax(0,d$mean-d$sd)
# Retain Figure 4's original 0--0.25 FDR scale when it contains all means;
# expand automatically if the added method exceeds it.
fdr_top <- if(figure_num==2L || max(d$mean[d$metric=="Empirical FDR"])>0.25) 1 else 0.25
d$upper <- pmin(ifelse(d$metric=="Empirical FDR",fdr_top,1),d$mean+d$sd)
write.csv(pc,file.path(out,"pc_replicates.csv"),row.names=FALSE)
write.csv(d,file.path(out,"summary.csv"),row.names=FALSE)
d$metric <- factor(d$metric,levels=c("Power","Empirical FDR"))
d$method <- factor(d$method,levels=methods)
if(figure_num==2L) {
  d$panel <- factor(d$arch,levels=c("Identity","Block","ER","AR1"))
  x_values <- c(0.1,1,4,10); d$x <- match(d$sigma_g2,x_values)
} else {
  d$panel <- factor(d$sigma_g2,levels=c(0.1,1,4,10),labels=paste0("sigma[g]^2==",c(0.1,1,4,10)))
  x_values <- c(100,500,1000,5000,10000); d$x <- match(d$n,x_values)
}
limits <- expand.grid(panel=levels(d$panel),metric=levels(d$metric),endpoint=c(0,1))
limits$panel <- factor(limits$panel,levels=levels(d$panel))
limits$metric <- factor(limits$metric,levels=levels(d$metric))
limits$x <- 1; limits$value <- limits$endpoint*ifelse(limits$metric=="Empirical FDR",fdr_top,1)
colors <- setNames(c("#D55E00","#E69F00","#CC79A7","#0072B2","#009E73"),methods)
shapes <- setNames(c(16,17,15,8,18),methods)
fig <- ggplot(d,aes(x=x,y=mean,color=method,fill=method,shape=method,group=method))+
  geom_blank(data=limits,aes(x=x,y=value),inherit.aes=FALSE)+
  geom_ribbon(aes(ymin=lower,ymax=upper),alpha=0.10,color=NA)+
  geom_line(linewidth=1.1)+geom_point(size=2.7,stroke=0.9)+
  facet_grid(metric~panel,scales="free_y",switch="y",
    labeller=labeller(panel=if(figure_num==4L) label_parsed else label_value))+
  scale_x_continuous(breaks=seq_along(x_values),labels=as.character(x_values))+
  scale_y_continuous(breaks=function(lim) if(max(lim)<=0.3) seq(0,.25,.05) else seq(0,1,.25))+
  scale_color_manual(values=colors)+scale_fill_manual(values=colors)+scale_shape_manual(values=shapes)+
  labs(x=if(figure_num==2L) expression("structured variance (" * sigma[g]^2 * ")") else "Sample size (n)",y=NULL,color=NULL,fill=NULL,shape=NULL)+
  theme_bw(base_size=17)+theme(strip.background=element_blank(),strip.placement="outside",
    strip.text=element_text(face="bold",size=17),axis.title.x=element_text(face="bold",size=18),
    axis.text=element_text(size=15.5),axis.text.x=element_text(angle=if(figure_num==4L) 45 else 0,
      hjust=if(figure_num==4L) 1 else .5),legend.position="bottom",legend.text=element_text(size=15),
    legend.key.width=grid::unit(1.35,"cm"),panel.grid.minor=element_blank())+
  guides(color=guide_legend(nrow=2,byrow=TRUE),fill=guide_legend(nrow=2,byrow=TRUE),
         shape=guide_legend(nrow=2,byrow=TRUE))
for(ext in c("pdf","png")) {
  candidate <- file.path(out,paste0("Figure",figure_num,"_with_PC_SuSiE.",ext))
  ggsave(candidate,fig,width=15.5,height=8,dpi=180)
}
# Promote only after both renders and all validations succeed.
for(ext in c("pdf","png")) {
  target <- file.path(repo_root,"inst","manuscript","figures",paste0("Figure",figure_num,".",ext))
  tmp <- tempfile(tmpdir=dirname(target),fileext=paste0(".",ext))
  stopifnot(file.copy(file.path(out,paste0("Figure",figure_num,"_with_PC_SuSiE.",ext)),tmp),
            file.rename(tmp,target))
}
writeLines(c(paste("Validated PC fits:",nrow(pc)),paste("Fitting warnings:",sum(pc$warning_count)),
  "100 paired replicates per PC-SuSiE condition; all ordinary-SuSiE replay checks passed.",
  "PC-SuSiE: 30 PCs from 1000 independent simulated query controls; response-only projection.",
  "Original four curves retained from original_summary CSV; susieLMM uses population covariance.",
  "Figure4 retains 85 SuSiE-inf replicates and 100 replicates for all other methods.",
  capture.output(sessionInfo())),file.path(out,"validation.txt"))
message("Promoted Figure",figure_num,".pdf and .png")
