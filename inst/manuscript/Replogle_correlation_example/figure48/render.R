#!/usr/bin/env Rscript
# Standalone reproduction of the frozen 48-gene Replogle NTC heatmap.
# Usage: Rscript --vanilla render.R OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript --vanilla render.R OUTPUT_DIRECTORY')
script_arg <- grep('^--file=',commandArgs(),value=TRUE)
if(length(script_arg)!=1L) stop('Run this script with Rscript.')
script_dir <- dirname(normalizePath(sub('^--file=','',script_arg)))
input_dir <- file.path(script_dir,'inputs')
out <- path.expand(args[1])
if(dir.exists(out) && length(list.files(out,all.files=TRUE,no..=TRUE)))
  stop('Output directory must be new or empty; existing figures are preserved.')
manifest <- read.csv(file.path(input_dir,'manifest.csv'),stringsAsFactors=FALSE)
stopifnot(!anyDuplicated(manifest$file),all(basename(manifest$file)==manifest$file))
input_paths <- file.path(input_dir,manifest$file)
if(!all(file.exists(input_paths))) stop('Missing frozen input files.')
if(!identical(unname(tools::md5sum(input_paths)),manifest$md5)) stop('Frozen input checksum mismatch.')
for(pkg in c('ggplot2','scales')) if(!requireNamespace(pkg,quietly=TRUE)) stop('Missing R package: ',pkg)
if(!capabilities('cairo')) stop('R with Cairo PDF support is required.')
suppressPackageStartupMessages(library(ggplot2))
gene_order <- read.csv(file.path(input_dir,'gene_order.csv'),stringsAsFactors=FALSE)
annotation <- read.csv(file.path(input_dir,'modules.csv'),stringsAsFactors=FALSE)
settings <- read.dcf(file.path(input_dir,'settings.dcf'))[1,]
correlations <- read.csv(file.path(input_dir,'correlations.csv'),check.names=FALSE,stringsAsFactors=FALSE)
genes <- gene_order$gene; n <- length(genes)
modules <- annotation$module; labels <- annotation$label; colors <- annotation$color
stopifnot(n==48L,!anyDuplicated(genes),identical(gene_order$position,seq_len(n)),
  length(modules)==6L,!anyDuplicated(modules),identical(gene_order$module,rep(modules,each=8)),
  identical(correlations$gene,genes),identical(names(correlations)[-1],genes),
  settings['Validation-cells']=='31664',as.numeric(settings['Color-limit'])==.6)
R <- as.matrix(correlations[,-1]);rownames(R)<-genes
stopifnot(is.numeric(R),identical(dim(R),c(48L,48L)),all(is.finite(R)),
  max(abs(R))<=1+1e-10,max(abs(R-t(R)))<1e-10,max(abs(diag(R)-1))<1e-10,
  min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)>-1e-8)
cores <- setNames(lapply(modules,function(m) genes[gene_order$module==m]),modules)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stem <- 'combined_module_cellcycle'
text_scale <- 1.2  # User-requested 20% increase relative to the original figure.
module_text_scale <- text_scale * 1.2  # Additional 20% for module names only.
h <- expand.grid(col=seq_len(n),row=seq_len(n))
h$r <- R[cbind(h$row,h$col)]
h$r[h$row==h$col] <- NA_real_
h$y <- n+1-h$row
p <- ggplot(h,aes(col,y,fill=r))+geom_tile()+
  geom_vline(xintercept=seq(8.5,n-7.5,by=8),color='#555555',linewidth=.45)+
  geom_hline(yintercept=seq(8.5,n-7.5,by=8),color='#555555',linewidth=.45)+
  annotate('rect',xmin=.5,xmax=n+.5,ymin=.5,ymax=n+.5,fill=NA,color='#555555',linewidth=.45)+
  scale_fill_gradient2(low='#2166ac',mid='white',high='#b2182b',midpoint=0,
    limits=c(-.6,.6),oob=scales::squish,na.value='#e5e5e5',
    breaks=c(-.6,-.3,0,.3,.6),name='Held-out gene–gene Pearson r',
    guide=guide_colorbar(barwidth=grid::unit(9,'cm'),barheight=grid::unit(.4,'cm'),title.position='top'))+
  scale_x_continuous(breaks=seq_len(n),labels=genes,expand=c(0,0))+
  scale_y_continuous(breaks=seq_len(n),labels=rev(genes),expand=c(0,0))+
  coord_fixed(xlim=c(.5,n+3.5),ylim=c(.5,n+3.5),clip='off')+
  labs(x=NULL,y=NULL,title='Six gene modules in Replogle non-targeting controls',
    subtitle=paste0(n,' frozen core genes • correlations in ',format(as.integer(settings['Validation-cells']),big.mark=','),' held-out cells'),
    caption='Red: positive correlation. Blue: negative correlation. Grey: self-correlation (omitted).\nGenes and within-module order fixed in discovery; boundaries mark the eight-gene cores.\nShared color scale saturates beyond ±0.6. Co-expression does not establish regulatory interactions.')+
  theme_minimal(base_size=12*text_scale)+theme(panel.grid=element_blank(),axis.ticks=element_blank(),
    axis.text.x=element_text(angle=60,hjust=1,vjust=1,size=10*text_scale,color='#222222'),
    axis.text.y=element_text(size=10*text_scale,color='#222222'),
    legend.position='bottom',legend.title=element_text(size=12*text_scale),
    plot.title=element_text(face='bold',size=19*text_scale),plot.subtitle=element_text(size=13*text_scale,margin=margin(b=12)),
    plot.caption=element_text(hjust=0,size=11*text_scale,lineheight=1.2,margin=margin(t=12)),
    plot.margin=margin(16,16,16,16))
for(i in seq_along(modules)) {
  lo <- (i-1)*8+.5; hi <- i*8+.5; mid <- (lo+hi)/2
  p <- p+annotate('rect',xmin=lo,xmax=hi,ymin=n+.7,ymax=n+1.05,fill=colors[i])+
    annotate('text',x=mid,y=n+2.25,label=labels[i],size=3.5*module_text_scale,fontface='bold',lineheight=.95)+
    annotate('rect',xmin=n+.7,xmax=n+1.05,ymin=n+1-hi,ymax=n+1-lo,fill=colors[i])+
    annotate('text',x=n+2.25,y=n+1-mid,label=labels[i],size=3.5*module_text_scale,fontface='bold',angle=270,lineheight=.95)
}
ggsave(file.path(out,paste0(stem,'_heatmap.pdf')),p,
       width=as.numeric(settings['Width-inches']),height=as.numeric(settings['Height-inches']),device=grDevices::cairo_pdf)
ggsave(file.path(out,paste0(stem,'_heatmap.png')),p,
       width=as.numeric(settings['Width-inches']),height=as.numeric(settings['Height-inches']),
       dpi=as.numeric(settings['PNG-dpi']),bg='white')
blocks <- expand.grid(module1=modules,module2=modules,stringsAsFactors=FALSE)
blocks$mean_gene_r <- mapply(function(m1,m2){
  z<-R[cores[[m1]],cores[[m2]],drop=FALSE]
  if(m1==m2) mean(z[upper.tri(z)]) else mean(z)
},blocks$module1,blocks$module2)
write.csv(blocks,file.path(out,paste0(stem,'_block_means.csv')),row.names=FALSE)
write.csv(data.frame(gene=genes,R,check.names=FALSE),file.path(out,paste0(stem,'_correlations.csv')),row.names=FALSE)
write.csv(gene_order,file.path(out,paste0(stem,'_gene_order.csv')),row.names=FALSE)
file.copy(file.path(input_dir,'manifest.csv'),file.path(out,'input_manifest.csv'))
file.copy(file.path(input_dir,'provenance.json'),file.path(out,'input_provenance.json'))
writeLines(c(paste('Slurm job:',Sys.getenv('SLURM_JOB_ID','not used')),
  'Frozen input checksum, gene order, symmetry, diagonal and positive-semidefinite checks passed.',
  capture.output(sessionInfo())),file.path(out,'sessionInfo.txt'))
message('Wrote 48-gene heatmap and audit files to ',normalizePath(out))
