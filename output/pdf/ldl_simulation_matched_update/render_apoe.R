# Figure 5: baseline, RSS, RSparsePro, IW, then summaries; no tuning fits.
# Reuses stored fits; does not rerun any model or change the 30-draw summaries.
args <- grep('^--file=',commandArgs(),value=TRUE)
out <- dirname(normalizePath(sub('^--file=','',args[1])))
root <- normalizePath(file.path(out,'../../..'))
source(file.path(root,'susieRobust-main/AoU-30-loci/32_apoe_local_figure/local_figure_helpers.R'))
source('output/pdf/ldl_simulation_matched_update/pip_style.R')
view <- readRDS(file.path(root,'output/pdf/ldl_simulation_matched_update/APOE_LDL_view.rds'))
case_colors <- c(RSS='#D55E00',IW='#0072B2',RSparsePro='#8C6BB1',reference='#C62828')
case_method_names <- c(RSS='SuSiE-RSS',IW='SuSiE-IW',RSparsePro='RSparsePro')
methods <- names(case_method_names)
two_method_points <- case_method_points
# Reuse the established three-method plotting functions without executing that
# older script's data loading, exports or manuscript mutations.
expressions <- parse(file.path(root,'output/pdf/ldl_rsparsepro_manuscript/update_figures.R'))
for(e in expressions) if(is.call(e) && identical(e[[1]],as.name('<-')) &&
  is.symbol(e[[2]]) && as.character(e[[2]]) %in%
  c('case_method_points','case_paired_boxes','case_cs_mean_panel')) eval(e)
view$pointer_panels <- c('A2','A3',paste0('B',1:3),paste0('C',1:3),paste0('D',1:3))
view$full_label_panel <- 'A1'
view$case$annotations$number <- LETTERS[view$case$annotations$number]
view$show_cs_legend <- FALSE
view$width <- 16;view$height <- 16.8;view$pointsize <- 18
view$x_axis <- 'index'

stopifnot(view$replication==1L)
# Shorter headings make room for larger manuscript-scale type.
panel_title <- function(id,title) {
  title <- sub('SuSiE-RSS','RSS',title,fixed=TRUE)
  title <- sub('SuSiE-IW','IW',title,fixed=TRUE)
  title <- sub('RMSE to in-sample RSS PIPs','RMSE to in-sample PIPs',title,fixed=TRUE)
  title <- sub('PIP variability across replications','PIP variability across draws',title,fixed=TRUE)
  label <- paste(id, gsub(' | ', '; ', title, fixed=TRUE))
  if (grepl('N_0', label, fixed=TRUE)) {
    parts <- strsplit(label, 'N_0', fixed=TRUE)[[1]]
    label <- bquote(bold(.(parts[1]) * italic(N)[plain("0")] * .(parts[2])))
  }
  mtext(label,side=3,line=.55,adj=0,font=2,cex=.97)
}
case_variance_panel <- function(view,id) {
  c<-view$case;field<-if(view$variance_scale=='sum') 'vector_variance' else 'mean_snp_variance'
  top<-max(c$summary[[field]],0);if(top==0) top<-1e-6
  plot(1:3,rep(0,3),type='n',xaxt='n',ylim=c(0,1.1*top),xlab='Reference sample size',
    ylab=if(view$variance_scale=='sum') 'Sum of PIP variances' else 'Mean per-SNP PIP variance',main='',las=1)
  axis(1,at=1:3,labels=format(as.integer(c$sizes),big.mark=',',trim=TRUE));grid(nx=NA,col='grey90')
  for(m in c$methods) {
    z<-c$summary[c$summary$method==m,];z<-z[match(as.integer(c$sizes),z$n_reference),]
    lines(1:3,z[[field]],lwd=1.8,col=case_colors[m])
    case_method_points(1:3,z[[field]],m)
  }
  panel_title(id,'PIP variability across replications')
}

case_pip_panel <- function(view,id,method='RSS',n=NULL,insample=FALSE) {
  c<-view$case;d<-c$d
  x<-if(view$x_axis=='index') seq_len(c$p) else d$variants$position/1e6
  xlab<-if(view$x_axis=='index') 'Variant index' else 'GRCh38 position (Mb)'
  if(insample) {
    pip<-d$baseline_pip[,'RSS'];cs<-c$baseline_cs[c$baseline_cs$method=='RSS',,drop=FALSE]
    title<-'In-sample SuSiE-RSS'
  } else {
    pip<-d$pip[,as.character(view$replication),n,method]
    cs<-d$cs_members[d$cs_members$replication==view$replication & d$cs_members$n_reference==as.integer(n) & d$cs_members$method==method,,drop=FALSE]
    title<-sprintf('%s | N_0 = %s',case_method_names[method],format(as.integer(n),big.mark=',',trim=TRUE))
  }
  names_cs<-unique(as.character(cs$CS));cols<-cs_palette(length(names_cs))
  plot(x,pip,type='n',ylim=c(0,1.02),xlab=if(method=='IW')xlab else '',xaxt=if(method=='IW')'s' else 'n',ylab='PIP',las=1,main='')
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

h <- file.path(root,'AoU-results/LDL/APOE_local_refit')
a <- read.delim(file.path(h,'marginal_association/associations_stable_logp.tsv'))
stopifnot(identical(a$variant_id,view$case$d$variants$variant_id),all(is.finite(a$neg_log10_p_stable)))

marginal_panel <- function() {
  x <- seq_len(nrow(a));y <- a$neg_log10_p_stable
  plot(x,y,type='n',ylim=c(0,1000),xlab='',xaxt='n',ylab=expression(-log[10](P)),las=1)
  grid(col='grey89',lty=3);points(x,y,pch=16,cex=.36,col='#555555')
  ann <- view$case$annotations
  # Labels stay within this panel; stable numbers are used in every PIP panel.
  label_y <- c(430,840,155,300)
  for(i in seq_len(nrow(ann))) {
    j<-ann$variant_index[i];left<-ann$number[i] %in% c('A','B')
    anchor<-if(left)1320 else 2100;lx<-anchor+if(left)-45 else 45
    segments(j,y[j],anchor,label_y[i],col='grey25',lwd=.7)
    text(lx,label_y[i],paste0(ann$number[i],': ',ann$label[i]),
         adj=if(left)1 else 0,cex=.82)
  }
  points(ann$variant_index,y[ann$variant_index],pch=16,cex=.65,col=case_colors['reference'])
  rug(ann$variant_index,col=adjustcolor(case_colors['reference'],.65),ticksize=.025)
  panel_title('A1','Marginal association')
}
record_panel <- function(r,id,title,show_x=FALSE) {
  x<-seq_len(view$case$p);pip<-r$pip;cs<-r$cs
  plot(x,pip,type='n',ylim=c(0,1.02),xlab=if(show_x)'Variant index' else '',xaxt=if(show_x)'s' else 'n',ylab='PIP',las=1)
  grid(col='grey89',lty=3);points(x,pip,pch=16,cex=.36,col='#222222')
  sets<-unique(as.character(cs$CS));cols<-cs_palette(length(sets))
  for(i in seq_along(sets)) {
    j<-match(unique(cs$variant_id[cs$CS==sets[i]]),view$case$d$variants$variant_id)
    stopifnot(!anyNA(j));points(x[j],pip[j],pch=1,cex=1.5,lwd=2.5,col=cols[i])
  }
  j<-view$case$hits[is.finite(pip[view$case$hits])]
  points(x[j],pip[j],pch=16,cex=.6,col=case_colors['reference'])
  rug(x[j],col=adjustcolor(case_colors['reference'],.65),ticksize=.025)
  case_snp_pointers(view,id,x,pip)
  if(!is.null(title)) panel_title(id,title)
}
in_sample_panel <- function(method,id) {
  r<-list(pip=view$case$d$baseline_pip[,method],
          cs=view$case$baseline_cs[view$case$baseline_cs$method==method,])
  record_panel(r,id,paste0('In-sample SuSiE-',method,' | 4 CS'),show_x=FALSE)
}
shared_legend <- function() {
  footer_height<-.48/par('din')[2]
  par(fig=c(0,1,0,footer_height),mar=c(0,0,0,0),oma=c(0,0,0,0),new=TRUE,cex=1)
  plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  widths<-strwidth(unname(case_method_names),cex=.95)+.04;left<-(1-sum(widths)-.08)/2
  for(m in methods) {
    lines(c(left,left+.025),c(.5,.5),col=case_colors[m],lwd=1.8)
    case_method_points(left+.0125,.5,m)
    text(left+.04,.5,case_method_names[m],adj=c(0,.5),cex=.95)
    left<-left+widths[match(m,methods)]+.04
  }
}
draw_main <- function() {
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mar=c(.45,3.8,1.8,.65),oma=c(2.25,0,.15,0),
    cex=1,cex.axis=.90,cex.lab=.95,mgp=c(2.15,.65,0),tcl=-.25)
  # Give D extra device height for its axis so all four PIP rows have equal plotting height.
  axis_space <- (3.0 - .45) * par('csi') * par('mex')
  row_height <- (par('din')[2] - sum(par('omi')[c(1,3)]) - 2 * axis_space) / 5
  layout(matrix(seq_len(15), ncol=3, byrow=TRUE),
         heights=row_height + c(0,0,0,axis_space,axis_space))
  par(cex=1)
  marginal_panel();in_sample_panel('RSS','A2');in_sample_panel('IW','A3')
  pip_height <- par('pin')[2]
  for(i in 1:3)case_pip_panel(view,paste0('B',i),'RSS',view$case$sizes[i])
  for(i in 1:3)case_pip_panel(view,paste0('C',i),'RSparsePro',view$case$sizes[i])
  par(mar=c(3.0,3.8,1.8,.65))
  for(i in 1:3)case_pip_panel(view,paste0('D',i),'IW',view$case$sizes[i])
  stopifnot(abs(par('pin')[2] - pip_height) < 1e-6)
  case_cs_mean_panel(view,'E1');case_paired_boxes(view,'E2','rmse');case_variance_panel(view,'E3')
  shared_legend()
}
# Separate parameter summary, retaining the original mean +/- SD conventions.
draw_parameters <- function() {
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(1,2),mar=c(3.5,4.3,2.3,.8),oma=c(.3,0,.2,0),
    cex=1,cex.axis=.85,cex.lab=.95,mgp=c(2.7,.7,0),tcl=-.25)
  case_parameter_panel(view,'A','eta0');case_parameter_panel(view,'B','lambda')
}
export <- function(name,draw,w,h,pointsize=16) {
  pdf(file.path(out,paste0(name,'.pdf')),width=w,height=h,pointsize=pointsize,useDingbats=FALSE)
  tryCatch(draw(),finally=dev.off())
  png(file.path(out,paste0(name,'.png')),width=w,height=h,units='in',res=140,pointsize=pointsize)
  tryCatch(draw(),finally=dev.off())
  stopifnot(file.copy(file.path(out,paste0(name,'.pdf')),file.path(root,'tex/figures',paste0(name,'.pdf')),overwrite=TRUE))
}
export('Figure3-APOE-LDL',draw_main,16,16.8,18)
export('APOE-mismatch-parameters',draw_parameters,11,5,18)

write.table(view$interval_summary,file.path(out,'parameter_and_CS_intervals.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(list(view=view,marginal=a),file.path(out,'figure_inputs.rds'))
cat('Updated Figure 5 and APOE parameter supplement.\n')
