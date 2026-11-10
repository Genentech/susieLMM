#!/usr/bin/env Rscript
# Standalone rendering from frozen aggregate CSV inputs. No RDS or raw data.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Usage: Rscript --vanilla render.R OUTPUT_DIRECTORY')
script <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
stopifnot(length(script)==1L)
input <- file.path(dirname(normalizePath(script)),'inputs');out<-path.expand(args[1])
if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE))) stop('Output directory must be new or empty.')
manifest<-read.csv(file.path(input,'manifest.csv'),stringsAsFactors=FALSE)
stopifnot(all(basename(manifest$file)==manifest$file),!anyDuplicated(manifest$file))
stopifnot(identical(unname(tools::md5sum(file.path(input,manifest$file))),manifest$md5))
for(pkg in c('ggplot2','patchwork','scales')) if(!requireNamespace(pkg,quietly=TRUE)) stop('Missing package: ',pkg)
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
read<-function(name)read.csv(file.path(input,name),stringsAsFactors=FALSE)
nd<-read('nodes.csv');pairs<-read('all_within_core_pairs.csv');ann<-read('modules.csv')
s<-read('community_summary.csv');runs<-read('validation_by_run.csv')
stopifnot(nrow(nd)==48L,!anyDuplicated(nd$gene),all(table(nd$module)==8L),nrow(pairs)==168L,
  all(table(pairs$module)==28L),nrow(s)==15L,!anyDuplicated(s$module),all(s$community_size>=5),
  nrow(runs)==2010L,all(table(runs$module)==134L),length(unique(runs$run))==134L,
  !anyDuplicated(paste(runs$module,runs$run)),setequal(runs$module,s$module),all(is.finite(runs$mean_r)))
# Reproduce the saved bootstrap in its original module/run iteration order.
set.seed(20261024);replication<-list()
for(k in unique(runs$module)) {
  z<-runs$mean_r[runs$module==k]
  bs<-replicate(2000,mean(sample(z,replace=TRUE)))
  replication[[k]]<-data.frame(module=k,mean_run_r=mean(z),lower=unname(quantile(bs,.025)),upper=unname(quantile(bs,.975)),positive_runs=sum(z>0),n_runs=length(z))
}
replication<-do.call(rbind,replication);rownames(replication)<-NULL
rr<-replication[match(s$module,replication$module),]
stopifnot(max(abs(rr$mean_run_r-s$mean_run_r))<1e-12,
 max(abs(rr$lower-s$run_bootstrap_lower))<1e-12,max(abs(rr$upper-s$run_bootstrap_upper))<1e-12,
 all(rr$positive_runs==round(s$fraction_runs_positive*134)))
s$positive_runs<-rr$positive_runs
# A: same display rule for each frozen core. Selection uses discovery only.
ed<-pairs[abs(pairs$discovery_r)>=.10,]
stopifnot(all(is.finite(ed$validation_r)),!anyDuplicated(paste(ed$module,ed$gene1,ed$gene2)))
nd$theta<-pi/2-2*pi*(nd$within_core_order-1)/8
nd$x<-cos(nd$theta);nd$y<-sin(nd$theta)
nd$lx<-1.16*nd$x;nd$ly<-1.16*nd$y
nd$hjust<-ifelse(nd$x>.2,0,ifelse(nd$x<(-.2),1,.5))
nd$fill<-ifelse(nd$supports_annotation==1,ann$color[match(nd$module,ann$module)],'white')
within<-tapply(pairs$validation_r,pairs$module,mean)
panel_labels<-paste0(gsub('\n',' ',ann$label,fixed=TRUE),'\nMean within-core r = ',sprintf('%.3f',within[ann$module]))
nd$panel<-factor(panel_labels[match(nd$module,ann$module)],levels=panel_labels)
ed$panel<-factor(panel_labels[match(ed$module,ann$module)],levels=panel_labels)
ed$x<-nd$x[match(ed$gene1,nd$gene)];ed$y<-nd$y[match(ed$gene1,nd$gene)]
ed$xend<-nd$x[match(ed$gene2,nd$gene)];ed$yend<-nd$y[match(ed$gene2,nd$gene)]
net<-ggplot()+
 geom_segment(data=ed,aes(x,y,xend=xend,yend=yend,color=validation_r,linewidth=abs(validation_r)),alpha=.9)+
 geom_point(data=nd,aes(x,y,fill=fill),shape=21,size=5,color='#344650',stroke=.8)+
 geom_text(data=nd,aes(lx,ly,label=gene,hjust=hjust),size=3.7)+facet_wrap(~panel,ncol=2)+
 scale_fill_identity()+scale_color_gradient2(low='#2166ac',mid='white',high='#b2182b',midpoint=0,limits=c(-.6,.6),oob=scales::squish,
   breaks=c(-.6,-.3,0,.3,.6),name='Held-out gene–gene Pearson r',guide=guide_colorbar(barwidth=grid::unit(7,'cm'),title.position='top'))+
 scale_linewidth_continuous(range=c(.4,2),limits=c(0,1),guide='none')+
 coord_equal(xlim=c(-1.9,1.9),ylim=c(-1.45,1.45),clip='off')+theme_void(base_size=12)+
 theme(strip.text=element_text(face='bold',size=12,margin=margin(8,0,12,0)),legend.position='bottom',
 plot.title=element_text(face='bold',size=17),plot.subtitle=element_text(size=12),plot.caption=element_text(hjust=0,size=10),
 panel.spacing=grid::unit(1.1,'lines'),plot.margin=margin(10,15,10,15))+
 labs(title='A  Networks of the six heatmap modules',
 subtitle='Edges: |discovery r| ≥ 0.10\nColor and thickness: held-out r and |r|',
 caption='All 48 genes retained. Filled nodes support the annotation; white nodes are other core members.\nWithin-core edges only; missing edges do not imply zero correlation. Colors saturate beyond ±0.6.')
# B: all 15 eligible discovered communities; original S/G2M sets are references in A.
s<-s[order(-s$discovery_mean_r),]
s$display<-factor(paste0(s$module,': ',s$label),levels=rev(paste0(s$module,': ',s$label)))
cols<-c(primary='#167b82',related='#789ea0',reference='#7c65a1',qualified='#c17d26',mixed='#888888')
q1<-ggplot(s,aes(y=display,x=mean_run_r,color=priority))+
 geom_vline(xintercept=0,color='#bbbbbb',linewidth=.35)+
 geom_errorbar(aes(xmin=run_bootstrap_lower,xmax=run_bootstrap_upper),orientation='y',width=.22)+geom_point(size=2.5)+
 geom_text(aes(x=.68,label=paste0(positive_runs,'/134')),color='#555555',size=4.5,hjust=1)+
 scale_color_manual(values=cols,guide='none')+scale_x_continuous(limits=c(-.01,.69),breaks=c(0,.2,.4,.6))+
 labs(x='Mean within-run gene correlation\n(95% run-bootstrap interval)',y=NULL,
 title='B  Replication across 134 held-out runs',subtitle='All 15 eligible communities\nRight labels: runs with positive mean r')+
 theme_minimal(base_size=16.5)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face='bold',size=21),plot.subtitle=element_text(size=15),axis.text.y=element_text(size=15),plot.margin=margin(10,15,10,10))
caption<-paste('Held out from gene/module discovery: 31,664 NTC cells in 134 complete Run_ID groups; run assignments were balanced within plate.',
 'Panel B: mean of within-run mean pairwise gene correlations; intervals resample the 134 runs (2,000 bootstrap draws). Runs receive equal weight.',
 'The original S-phase/G2M cores in A differ from the network-discovered reference communities in B. Intervals are conditional; runs are not independent biological cohorts.',
 'Co-expression does not establish regulatory interactions. Module labels and their prioritization are exploratory.',sep='\n')
combined<-(patchwork::wrap_elements(full=net)|patchwork::wrap_elements(full=q1))+plot_layout(widths=c(1,1.08))+plot_annotation(
 title='Supplementary candidate: gene networks and held-out reproducibility',caption=caption,
 theme=theme(plot.title=element_text(face='bold',size=20),plot.caption=element_text(hjust=0,size=11,lineheight=1.2),plot.margin=margin(15,15,15,15)))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveplot<-function(p,stem,w,h){
 ggsave(file.path(out,paste0(stem,'.pdf')),p,width=w,height=h,device=grDevices::cairo_pdf)
 ggsave(file.path(out,paste0(stem,'.png')),p,width=w,height=h,dpi=180,bg='white')
}
saveplot(combined,'supplementary_networks_replication',23,12)
saveplot(net,'six_module_networks',12,12)
saveplot(q1+labs(caption='Each point averages the 134 runs equally; 95% intervals resample runs, conditional on the frozen gene cores.')+theme(plot.caption=element_text(hjust=0,size=15)),'all_community_replication',12,10)
write.csv(nd,file.path(out,'network_nodes.csv'),row.names=FALSE)
write.csv(ed,file.path(out,'displayed_network_edges.csv'),row.names=FALSE)
write.csv(replication,file.path(out,'recomputed_run_bootstrap.csv'),row.names=FALSE)
write.csv(data.frame(module=ann$module,nodes=8,edges=as.integer(table(factor(ed$module,levels=ann$module))),mean_within_core_r=unname(within[ann$module])),file.path(out,'network_summary.csv'),row.names=FALSE)
file.copy(file.path(input,'manifest.csv'),file.path(out,'input_manifest.csv'))
file.copy(file.path(input,'provenance.json'),file.path(out,'input_provenance.json'))
writeLines(c(paste('Slurm job:',Sys.getenv('SLURM_JOB_ID','not used')),
 'Input checksum, all 48 genes, all 15 communities, 134 runs per community and original bootstrap reproduction checks passed.',capture.output(sessionInfo())),file.path(out,'sessionInfo.txt'))
message('Rendered supplementary candidate to ',normalizePath(out))
