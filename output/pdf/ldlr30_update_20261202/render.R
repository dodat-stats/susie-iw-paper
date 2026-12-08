# Completed matched LDLR 30-draw experiment: all three methods, all panels.
out <- 'output/pdf/ldlr30_update_20261202'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
source('susieRobust-main/AoU-30-loci/36_ldl_three_case_figures/local_figure_helpers.R')
source('output/pdf/ldl_simulation_matched_update/pip_style.R')
v <- readRDS(file.path(out,'LDLR_SMARCA4_LDL_view.rds'))
c <- v$case
stopifnot(c$B==30L,c$J==2484L,c$p==2561L,length(c$methods)==3L)
a <- read.delim('AoU-results/LDL/simulation-matched/ldl_ldlr30_sim_matched_plot_data/plot_data/LDLR_SMARCA4_LDL/associations.tsv')
stopifnot(identical(a$variant_id,c$d$variants$variant_id))
rsids <- c$annotations$label
case_colors <- c(RSS='#D55E00',IW='#0072B2',RSparsePro='#8C6BB1',reference='#C62828')
case_method_names <- c(RSS='SuSiE-RSS',IW='SuSiE-IW',RSparsePro='RSparsePro')
# Reuse the exact three-method summary rendering used for APOE.
two_method_points <- case_method_points
for(e in parse('output/pdf/ldl_rsparsepro_manuscript/update_figures.R'))
  if(is.call(e) && identical(e[[1]],as.name('<-')) && is.symbol(e[[2]]) &&
     as.character(e[[2]]) %in% c('case_method_points','case_paired_boxes','case_cs_mean_panel')) eval(e)
panel_title <- function(id,title) {
  title <- sub('SuSiE-RSS','RSS',title,fixed=TRUE)
  title <- sub('SuSiE-IW','IW',title,fixed=TRUE)
  title <- sub('PIP variability across replications','PIP variability across draws',title,fixed=TRUE)
  title <- sub('RMSE to in-sample RSS PIPs','RMSE to in-sample PIPs',title,fixed=TRUE)
  title <- sub('n = ', 'N_0 = ', title, fixed=TRUE)
  label <- paste(id,gsub(' | ','; ',title,fixed=TRUE))
  if (grepl('N_0', label, fixed=TRUE)) {
    parts <- strsplit(label, 'N_0', fixed=TRUE)[[1]]
    label <- bquote(bold(.(parts[1]) * italic(N)[plain("0")] * .(parts[2])))
  }
  mtext(label,side=3,line=.55,adj=0,font=2,cex=.97)
}
marginal <- function() {
  x <- seq_len(nrow(a)); y <- a$neg_log10_p; j <- c$hits
  plot(x,y,type='n',ylim=c(0,110),xlab='',xaxt='n',ylab=expression(-log[10](P)),las=1)
  grid(col='grey89',lty=3);points(x,y,pch=16,cex=.36,col='#444444')
  # Place C/D in the clear upper-right area, away from the association peaks.
  tx <- c(850,850,1700,1700);ty <- c(98,65,58,83)
  segments(j,y[j],tx,ty,col='grey25',lwd=.7)
  for(i in seq_along(j)) {
    left <- c$annotations$side[i]=='left'
    text(tx[i]+if(left)-30 else 30,ty[i],paste0(LETTERS[i],': ',rsids[i]),
         adj=if(left)1 else 0,cex=.69)
  }
  points(j,y[j],pch=16,cex=.65,col=case_colors['reference'])
  panel_title('A1','Marginal associations')
}
shared_legend <- function() {
  par(mar=c(0,0,0,0));plot.new();plot.window(c(0,1),c(0,1))
  for(i in 1:3) {
    x <- c(.20,.45,.70)[i];m <- c$methods[i]
    segments(x-.035,.5,x+.035,.5,col=case_colors[m],lwd=1.8)
    case_method_points(x,.5,m,cex=1.1)
    text(x+.05,.5,case_method_names[m],adj=0,cex=.95)
  }
}
case_variance_panel <- function(view,id) {
  c<-view$case;field<-'vector_variance'
  top<-max(c$summary[[field]],0);if(top==0)top<-1e-6
  plot(1:3,rep(0,3),type='n',xaxt='n',ylim=c(0,1.1*top),
       xlab='Reference sample size',ylab='Sum of PIP variances',las=1)
  axis(1,1:3,format(as.integer(c$sizes),big.mark=',',trim=TRUE));grid(nx=NA,col='grey90')
  for(m in c$methods) {
    z<-c$summary[c$summary$method==m,];z<-z[match(as.integer(c$sizes),z$n_reference),]
    lines(1:3,z[[field]],lwd=1.8,col=case_colors[m]);case_method_points(1:3,z[[field]],m)
  }
  panel_title(id,'PIP variability across replications')
}
main_figure <- function() {
  old <- par(no.readonly=TRUE);on.exit(par(old))
  par(mar=c(.45,3.8,1.8,.65),oma=c(0,0,.15,0),
      cex=1,cex.axis=.90,cex.lab=.95,mgp=c(2.15,.65,0),tcl=-.25)
  axis_space <- (3.0-.45)*par('csi')*par('mex')
  footer <- .48
  row_height <- (par('din')[2]-sum(par('omi')[c(1,3)])-footer-2*axis_space)/5
  layout(rbind(matrix(1:15,5,3,byrow=TRUE),rep(16,3)),
         heights=c(row_height+c(0,0,0,axis_space,axis_space),footer))
  par(cex=1)
  marginal()
  case_pip_panel(v,'A2','RSS',insample=TRUE,show_x=FALSE)
  case_pip_panel(v,'A3','IW',insample=TRUE,show_x=FALSE)
  for(i in 1:3)case_pip_panel(v,paste0('B',i),'RSS',c$sizes[i],show_x=FALSE)
  for(i in 1:3)case_pip_panel(v,paste0('C',i),'RSparsePro',c$sizes[i],show_x=FALSE)
  par(mar=c(3.0,3.8,1.8,.65))
  for(i in 1:3)case_pip_panel(v,paste0('D',i),'IW',c$sizes[i],show_x=TRUE)
  case_cs_mean_panel(v,'E1');case_paired_boxes(v,'E2','rmse');case_variance_panel(v,'E3')
  shared_legend()
}
pdf(file.path(out,'LDLR-SMARCA4-case-study.pdf'),width=16,height=16.8,pointsize=18,useDingbats=FALSE)
main_figure();dev.off()
pdf(file.path(out,'LDLR-SMARCA4-IW-parameters.pdf'),width=11,height=5,pointsize=18,useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(4.2,4.6,2.2,.8),mgp=c(2.8,.65,0),tcl=-.25)
case_parameter_panel(v,'A','eta0');case_parameter_panel(v,'B','lambda');dev.off()
write.table(c$summary,file.path(out,'summary.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(v$interval_summary,file.path(out,'interval_summary.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(v$selected_hits,file.path(out,'replication1_highlighted_PIPs.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(v$selected_fits,file.path(out,'replication1_fits.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(c$agreement,file.path(out,'baseline_agreement.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(c$distances,file.path(out,'RMSE_per_replication.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(c$summary);print(v$interval_summary);print(v$selected_fits)

dir.create('tex/figures', recursive=TRUE, showWarnings=FALSE)
file.copy(file.path(out,c('LDLR-SMARCA4-case-study.pdf','LDLR-SMARCA4-IW-parameters.pdf')), 'tex/figures', overwrite=TRUE)
