# Same 23-color CS palette and outline defaults as susieRobust::plot_pip.
# This changes rendering only; PIPs, set membership and method colors are untouched.
cs_palette <- function(n) rep(c(
  "dodgerblue2", "green4", "#6A3D9A", "#FF7F00", "gold1",
  "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F",
  "gray70", "khaki2", "maroon", "orchid1", "deeppink1", "blue1",
  "steelblue4", "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown"
), length.out=n)

case_pip_panel <- function(view,id,method='RSS',n=NULL,insample=FALSE,show_x=TRUE) {
  c<-view$case;d<-c$d
  x<-if(view$x_axis=='index') seq_len(c$p) else d$variants$position/1e6
  xlab<-if(view$x_axis=='index') 'Variant index' else 'GRCh38 position (Mb)'
  if(insample) {
    pip<-d$baseline_pip[,method];cs<-c$baseline_cs[c$baseline_cs$method==method,,drop=FALSE]
    title<-paste('In-sample',case_method_names[method])
  } else {
    pip<-d$pip[,as.character(view$replication),n,method]
    cs<-d$cs_members[d$cs_members$replication==view$replication & d$cs_members$n_reference==as.integer(n) & d$cs_members$method==method,,drop=FALSE]
    title<-sprintf('%s | n = %s',case_method_names[method],format(as.integer(n),big.mark=',',trim=TRUE))
  }
  names_cs<-unique(as.character(cs$CS));cols<-cs_palette(length(names_cs))
  plot(x,pip,type='n',ylim=c(0,1.02),xlab=if(show_x)xlab else '',xaxt=if(show_x)'s' else 'n',ylab='PIP',las=1,main='')
  grid(col='grey89',lty=3);points(x,pip,pch=16,cex=.36,col='#222222')
  for(i in seq_along(names_cs)) {
    j<-match(unique(cs$variant_id[cs$CS==names_cs[i]]),d$variants$variant_id)
    if(anyNA(j)) stop('Unknown plotted CS variant')
    points(x[j],pip[j],pch=1,cex=1.5,lwd=2.5,col=cols[i])
  }
  present<-is.finite(pip[c$hits]);j<-c$hits[present]
  points(x[j],pip[j],pch=16,cex=.6,col=case_colors['reference'])
  if(length(j)) rug(x[j],col=adjustcolor(case_colors['reference'],.65),ticksize=.025)
  if(view$show_cs_legend&&length(names_cs)) {
    labels<-vapply(names_cs,function(name) sprintf('%s (%d)',name,length(unique(cs$variant_id[cs$CS==name]))),character(1))
    legend('topright',labels,col=cols[seq_along(names_cs)],pch=1,pt.lwd=2.5,bty='n',cex=.58,ncol=if(length(names_cs)>6)2 else 1)
  }
  case_snp_pointers(view,id,x,pip)
  panel_title(id,sprintf('%s | %d CS',title,length(names_cs)))
}

