# Restyle saved APOE RSS fits only; no model fitting or changes to PIPs/CSs.
args <- grep('^--file=',commandArgs(),value=TRUE)
out <- dirname(normalizePath(sub('^--file=','',args[1])))
root <- normalizePath(file.path(out,'../../..'))
source(file.path(root,'output/pdf/ldl_simulation_matched_update/pip_style.R'))
folder <- file.path(root,'AoU-results/LDL/APOE_local_refit/eta0_tuning_1500_v1')
fits <- lapply(c(3,4),function(L)readRDS(file.path(folder,paste0('RSS_L',L,'.rds'))))
names(fits)<-c('3','4')
stopifnot(identical(fits[[1]]$variant_ids,fits[[2]]$variant_ids))
ids <- fits[[1]]$variant_ids
positions <- as.numeric(vapply(strsplit(ids,':',fixed=TRUE),`[`,character(1),2))/1e6
annotations <- data.frame(letter=LETTERS[1:4],id=c('chr19:44908684:T:C','chr19:44908822:C:T','chr19:44935906:C:G','chr19:44927023:C:G'))
annotations$j <- match(annotations$id,ids);stopifnot(!anyNA(annotations$j))
red <- '#C62828'
panel <- function(r,L,id,detail=FALSE) {
  pip<-r$pip;sets<-unique(as.character(r$cs$CS));cols<-cs_palette(length(sets))
  stopifnot(length(sets)==L,all(table(r$cs$CS)==1),length(pip)==length(ids))
  xrange<-if(detail)c(44.904,44.943) else range(positions)
  plot(positions,pip,type='n',xlim=xrange,ylim=c(-.025,1.04),las=1,
       xlab='Chromosome 19 position (Mb)',ylab='PIP',main='',yaxt='n')
  axis(2,at=seq(0,1,.2),las=1)
  grid(col='grey89',lty=3)
  points(positions,pip,pch=16,cex=.36,col='#222222')
  for(i in seq_along(sets)) {
    j<-match(r$cs$variant_id[r$cs$CS==sets[i]],ids);stopifnot(!anyNA(j))
    points(positions[j],pip[j],pch=1,cex=1.5,lwd=2.5,col=cols[i])
  }
  j<-annotations$j
  points(positions[j],pip[j],pch=16,cex=.60,col=red)
  rug(positions[j],col=adjustcolor(red,.65),ticksize=.025)
  if(detail) {
    label_x<-positions[j]+c(-.0015,.0015,.0011,-.0011)
    label_y<-ifelse(pip[j]>.5,pip[j]-.20,.18)
    for(i in seq_along(j)) {
      segments(positions[j[i]],pip[j[i]],label_x[i],label_y[i]+if(pip[j[i]]>.5).035 else -.035,col='grey25',lwd=.7)
      text(label_x[i],label_y[i],annotations$letter[i],cex=.88,col='#222222')
    }
  }
  title<-sprintf('%s RSS | L = %s | %s CS%s',id,L,length(sets),if(detail)' | APOE detail' else '')
  mtext(title,side=3,line=.65,adj=0,cex=.98)
}
draw <- function() {
 old<-par(no.readonly=TRUE);on.exit(par(old))
 par(mfrow=c(2,2),mar=c(4.1,4.2,2.4,.7),oma=c(0,0,0,0),mgp=c(2.6,.75,0),tcl=-.25,cex.axis=.95,cex.lab=1)
 panel(fits[['3']],3,'A1');panel(fits[['3']],3,'A2',TRUE)
 panel(fits[['4']],4,'B1');panel(fits[['4']],4,'B2',TRUE)
}
pdf(file.path(out,'APOE-RSS-L3-L4.pdf'),width=12,height=7.3,pointsize=14,useDingbats=FALSE);draw();dev.off()
file.copy(file.path(out,'APOE-RSS-L3-L4.pdf'),file.path(root,'tex/figures/APOE-RSS-L3-L4.pdf'),overwrite=TRUE)
