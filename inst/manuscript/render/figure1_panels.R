args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
script <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)))
script_dir <- dirname(script)
root <- normalizePath(args[1])
input_dir <- file.path(script_dir, 'inputs/figure1')
source(file.path(script_dir,'figure1_helpers.R'))
b <- as.matrix(read.csv(file.path(input_dir,'edge_weights.csv'),row.names=1,check.names=FALSE))
# Additional inhibitory cross-talk is illustrative, not inferred biology.
added <- data.frame(source=c(4L,18L,29L),target=c(7L,13L,28L),motif=c('cross-branch inhibition','negative feedback','downstream cross-talk'))
stopifnot(all(b[cbind(added$target,added$source)]==0))
b[cbind(added$target,added$source)] <- -.4
write.csv(added,file.path(root,'added_inhibitory_links.csv'),row.names=FALSE)
write.csv(b,file.path(root,'illustrative_edge_weights.csv'))
network <- function() {
 heading('A','Illustrative network creates\ngene-gene dependence','')
 module_cols <- c('#348C95','#D69A37','#9273AC')
 px <- py <- numeric(30)
 for(m in 0:2) {
  off <- .035+m*.325
  px[m*10+1]<-off+.13;py[m*10+1]<-.67
  for(k in 0:2){
   px[m*10+k+2]<-off+.025+k*.10;py[m*10+k+2]<-.48
   px[m*10+5+2*k]<-off+k*.10;py[m*10+5+2*k]<-.29
   px[m*10+6+2*k]<-off+.05+k*.10;py[m*10+6+2*k]<-.16
  }
  txt(paste('Module',m+1),off+.13,.79,13,col=module_cols[m+1],font=2)
  txt(sprintf('G%02d',m*10+1),off+.13,.725,11)
 }
 W<-convertWidth(unit(1,'npc'),'mm',TRUE);H<-convertHeight(unit(1,'npc'),'mm',TRUE)
 for(target in 1:30) for(source in 1:30) if(b[target,source]!=0) {
  p1<-c(px[source]*W,py[source]*H);p2<-c(px[target]*W,py[target]*H)
  cross<-(target-1)%/%10!=(source-1)%/%10
  feedback <- source==18L && target==13L
  if(cross || feedback) {
   if(feedback) {
    ctrl1<-p1+c(13,4);ctrl2<-p2+c(13,-4)
   } else {
    ctrl1<-p1+c(8,12);ctrl2<-p2+c(-8,12)
   }
   tt<-seq(0,1,length.out=60)
   path<-sapply(tt,function(t)(1-t)^3*p1+3*(1-t)^2*t*ctrl1+3*(1-t)*t^2*ctrl2+t^3*p2)
   distances1<-sqrt(colSums((path-p1)^2));distances2<-sqrt(colSums((path-p2)^2))
   path<-path[,distances1>3.5 & distances2>4,drop=FALSE]
  } else {
   vec<-(p2-p1)/sqrt(sum((p2-p1)^2));path<-cbind(p1+vec*3.5,p2-vec*4)
  }
  col<-if(b[target,source]>0)'#398397' else '#BB4B43'
  line(path[1,]/W,path[2,]/H,col,1.3,b[target,source]>0)
  if(b[target,source]<0) {
   last<-path[,ncol(path)];direction<-last-path[,ncol(path)-1];direction<-direction/sqrt(sum(direction^2))
   perp<-c(-direction[2],direction[1])*2.2
   line(c(last[1]-perp[1],last[1]+perp[1])/W,c(last[2]-perp[2],last[2]+perp[2])/H,col,1.5)
  }
 }
 for(i in 1:30)grid.circle(px[i],py[i],r=unit(2.8,'mm'),gp=gpar(fill=module_cols[(i-1)%/%10+1],col='white',lwd=.8))
 line(c(.17,.24),c(.055,.055),'#398397',1.5,TRUE);txt('Activation',.26,.055,11,just='left')
 line(c(.56,.63),c(.055,.055),'#BB4B43',1.5);line(c(.63,.63),c(.040,.070),'#BB4B43',1.5);txt('Inhibition',.65,.055,11,just='left')
}
for(nm in c('A','C')) {
 cairo_pdf(file.path(root,'panels',paste0('panel_',nm,'.pdf')),width=7.5,height=if(nm=='A')5.2 else 5.5,family='sans')
 grid.newpage();pushViewport(viewport(width=.98,height=.98));if(nm=='A')network() else panelC();popViewport();dev.off()
}
