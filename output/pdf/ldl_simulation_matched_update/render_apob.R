# Render the new 30-draw exports using the existing manuscript layout.
source('susieRobust-main/AoU-30-loci/36_ldl_three_case_figures/local_figure_helpers.R')
source('output/pdf/ldl_simulation_matched_update/pip_style.R')
v <- readRDS('output/pdf/ldl_simulation_matched_update/APOB_LDL_view.rds')
a <- read.delim('AoU-results/LDL/simulation-matched/ldl_apob30_sim_matched_plot_data/plot_data/APOB_LDL/associations.tsv')
stopifnot(identical(a$variant_id,v$case$d$variants$variant_id))
methods <- c('RSS','RSparsePro','IW');v$case$methods<-methods
case_colors['RSparsePro'] <- '#8C6BB1'
case_method_names['RSparsePro'] <- 'RSparsePro'
v$case$annotations$number <- LETTERS[v$case$annotations$number]
v$pointer_panels <- c('A2','A3',paste0('B',1:3),paste0('C',1:3),paste0('D',1:3))
v$full_label_panel <- 'none' # Full IDs are given in the association panel.
panel_title <- function(id,title) mtext(paste(id,gsub(' | ', '; ', title, fixed=TRUE)),side=3,line=.65,adj=0,font=2,cex=.85)
out <- 'tex/figures'
pdf(file.path(out,'APOB-LDL-PIPs.pdf'),width=12,height=11.6,pointsize=13,useDingbats=FALSE)
par(mar=c(.5,4,2,.5),oma=c(.5,0,0,0),cex=1,
    cex.axis=.85,cex.lab=.9,mgp=c(2.5,.65,0),tcl=-.25)
axis_space <- 3 * par('csi') * par('mex')
row_height <- (par('din')[2] - sum(par('omi')[c(1,3)]) - axis_space) / 4
layout(matrix(seq_len(12),ncol=3,byrow=TRUE),heights=row_height+c(0,0,0,axis_space))
par(cex=1)
x <- seq_len(nrow(a));j <- v$case$annotations$variant_index
plot(x,a$neg_log10_p,type='n',ylim=c(0,86),xlab='',xaxt='n',
     ylab=expression(-log[10](italic(P))),las=1)
grid(col='grey89',lty=3);points(x,a$neg_log10_p,pch=16,cex=.35,col='#444444')
points(j,a$neg_log10_p[j],pch=16,cex=.8,col=case_colors['reference'])
tx <- c(2050,650,650); ty <- c(78,60,35)
segments(j,a$neg_log10_p[j],tx,ty-2,col=case_colors['reference'],lwd=.8)
text(tx,ty,paste0(v$case$annotations$number,': ',v$case$annotations$rsid),cex=.7,col=case_colors['reference'])
panel_title('A1','Marginal associations')
case_pip_panel(v,'A2','RSS',insample=TRUE,show_x=FALSE)
case_pip_panel(v,'A3','IW',insample=TRUE,show_x=FALSE)
pip_height <- par('pin')[2]
for(i in 1:3) case_pip_panel(v,paste0('B',i),'RSS',v$case$sizes[i],show_x=FALSE)
for(i in 1:3) case_pip_panel(v,paste0('C',i),'RSparsePro',v$case$sizes[i],show_x=FALSE)
par(mar=c(3.5,4,2,.5))
for(i in 1:3) case_pip_panel(v,paste0('D',i),'IW',v$case$sizes[i])
stopifnot(abs(par('pin')[2]-pip_height)<1e-6)
dev.off()
pdf(file.path(out,'APOB-LDL-stability.pdf'),width=12,height=7,pointsize=13,useDingbats=FALSE)
par(mfrow=c(2,3),mar=c(3.8,4.5,2,.6),oma=c(.5,0,0,0),cex=1,
    cex.axis=.85,cex.lab=.9,mgp=c(2.8,.65,0),tcl=-.25)
case_cs_mean_panel(v,'A');case_paired_boxes(v,'B','rmse');case_variance_panel(v,'C')
case_parameter_panel(v,'D','eta0');case_parameter_panel(v,'E','lambda')
plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
for(i in seq_along(methods)) {
 m <- methods[i]; y <- c(.75,.5,.25)[i]
 lines(c(.1,.3),c(y,y),col=case_colors[m],lwd=1.8)
 case_method_points(.2,y,m);text(.38,y,case_method_names[m],adj=0,cex=1)
}
dev.off()
