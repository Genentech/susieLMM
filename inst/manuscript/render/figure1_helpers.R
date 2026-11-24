library(grid)
ink <- '#192A38'; muted <- '#526574'; border <- '#CCD5DC'
colors <- c('#248B8A','#C07B25','#8564AB')
pales <- c('#EDF7F6','#FCF4E8','#F4EFF9')
heat <- colorRampPalette(c('#2166AC','#F7F7F7','#B2182B'))(257)
value_col <- function(z) heat[pmax(1,pmin(257,round((z+1)*128)+1))]
txt <- function(label,x,y,size=12,col=ink,font=1,just='centre',rot=0) grid.text(label,x,y,just=just,rot=rot,gp=gpar(fontsize=size,col=col,fontface=font,fontfamily='sans',lineheight=1.12))
rect <- function(x,y,w,h,fill='white',col=border,lwd=.8) grid.rect(x,y,w,h,gp=gpar(fill=fill,col=col,lwd=lwd))
roundrect <- function(x,y,w,h,fill='white',col=border,r=3) grid.roundrect(x,y,w,h,r=unit(r,'mm'),gp=gpar(fill=fill,col=col,lwd=.8))
line <- function(x,y,col=border,lwd=1,arrow=FALSE) grid.lines(x,y,gp=gpar(col=col,lwd=lwd),arrow=if(arrow) grid::arrow(length=unit(1.7,'mm'),type='closed') else NULL)
heading <- function(letter,title,subtitle) {
 txt(letter,.015,.965,33.3,font=2,just='left'); txt(title,.09,if(grepl('\n',title,fixed=TRUE)) .925 else .965,27.1,font=2,just='left')
 txt(subtitle,.015,.903,10.8,col=muted,just='left')
}
heatmat <- function(m,x,y,w,h,zlim=1,outline=TRUE) {
 nr <- nrow(m); nc <- ncol(m)
 for(i in seq_len(nr)) for(j in seq_len(nc)) rect(x+(j-.5)*w/nc,y-(i-.5)*h/nr,w/nc,h/nr,value_col(m[i,j]/zlim),NA)
 if(outline) rect(x+w/2,y-h/2,w,h,NA,border,.6)
}
panelC <- function() {
 heading('C','Sparse regression schematic','')
 # Fixed, entirely illustrative values. They satisfy y = X beta + r.
 X <- matrix(c(.6,.8,.7,.5,.6, -.1,.1,0,.2,.1, .2,.1,.3,.2,.1,
               .1,0,.2,.1,0, .7,.8,.5,.6,.7, .1,.2,.1,0,.2,
               -.2,.1,0,.1,.2, .1,.2,0,.1,.2, .7,.6,.8,.7,.6,
               .3,.2,.1,.3,.2, -.2,-.1,.1,0,.1, .2,.3,.1,.2,.1,
               -.1,-.2,.1,0,-.1, .2,.1,.3,.2,.1, -.6,-.7,-.5,-.6,-.7,
               .1,.2,-.1,0,.1, .2,0,-.1,.1,.2, .1,.2,.1,.3,.2),nrow=15)
 beta <- c(0,.9,0,0,-.7,0)
 r <- rep(c(.20,-.18,.12),each=5) + rep(c(-.03,.02,0,.04,-.01),3)
 y <- drop(X%*%beta+r)
 top <- .765; ht <- .265
 heatmat(matrix(y,ncol=1),.07,top,.058,ht)
 heatmat(X,.245,top,.33,ht)
 heatmat(matrix(beta,ncol=1),.645,top,.058,ht)
 heatmat(matrix(r,ncol=1),.845,top,.058,ht)
 for(j in c(2,5)) rect(.245+(j-.5)*.33/6,top-ht/2,.33/6,ht,NA,ink,1.5)
 for(i in 1:6) txt(if(beta[i]==0) '0' else sprintf('%+.1f',beta[i]),.674,top-(i-.5)*ht/6,12,col=if(beta[i]==0) muted else 'white',font=if(beta[i]==0) 1 else 2)
 txt('=',.184,top-ht/2,23);txt('\u00d7',.61,top-ht/2,18)
 txt('+',.775,top-ht/2,23)
 for(k in 1:3) {
  rect(.057,top-(k-.5)*ht/3,.006,ht/3,colors[k],NA)
  rect(.232,top-(k-.5)*ht/3,.006,ht/3,colors[k],NA)
  rect(.832,top-(k-.5)*ht/3,.006,ht/3,colors[k],NA)
 }
 txt(expression(bold(y)),.099,.815,23)
 txt(expression(bold(X)),.410,.815,23)
 txt(expression(beta),.674,.815,24)
 txt(expression(bold(r)),.874,.815,23)
 txt('Query\nresponse',.099,.45,13)
 txt('Reference perturbation\nfingerprints',.41,.45,13)
 txt('Sparse\neffects',.674,.45,13)
 txt('Residual',.874,.45,13)
 line(c(.03,.97),c(.373,.373),border,.8)
 # Show model equations without suggesting a particular covariance structure.
 for(k in 1:2) roundrect(c(.255,.755)[k],.235,.455,.24,'#F8FAFC',border,2)
 txt('Ordinary SuSiE',.255,.305,18,font=2)
 txt('susieLMM',.755,.305,18,font=2)
 txt(expression(Cov(bold(r))==sigma^2*bold(I)),.255,.205,19)
 txt(expression(Cov(bold(r))==sigma[g]^2*Sigma+sigma^2*bold(I)),.755,.205,18)
}
