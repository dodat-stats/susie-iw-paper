# Plot existing RSparsePro results, without rerunning fits or changing the manuscript.
args <- grep('^--file=', commandArgs(), value=TRUE)
out <- dirname(normalizePath(sub('^--file=', '', args[1])))
root <- normalizePath(file.path(out, '../../..'))
source(file.path(root, 'susieRobust-main/AoU-30-loci/32_apoe_local_figure/local_figure_helpers.R'))
source('output/pdf/ldl_simulation_matched_update/pip_style.R')
view <- readRDS(file.path(out, 'APOE_LDL_view.rds'))
fs <- read.delim(file.path(root, 'AoU-results/LDL/simulation-matched/ldl_apoe30_sim_matched_summary/fit_summary.tsv'),
                stringsAsFactors=FALSE)
fs <- subset(fs, locus=='APOE_LDL' & replication>0 & method=='RSparsePro')
stopifnot(nrow(fs)==90, !anyDuplicated(fs[c('replication','n_reference')]),
          all(fs$status=='converged'))
case_method_names <- c(RSS='SuSiE-RSS', IW='SuSiE-IW', RSparsePro='RSparsePro')
view$case$annotations$number <- LETTERS[view$case$annotations$number]
view$show_cs_legend <- FALSE
view$full_label_panel <- 'none'
sizes <- c('5000','1500','500')
for (b in 1:30) for (n in sizes) {
  cs <- subset(view$case$d$cs_members,
               method=='RSparsePro' & replication==b & n_reference==as.integer(n))
  row <- fs[fs$replication==b & fs$n_reference==as.integer(n),]
  stopifnot(length(unique(cs$CS))==row$n_cs,
            view$case$d$n_cs[as.character(b),n,'RSparsePro']==row$n_cs)
}

draw_replicates <- function(reps) {
  stopifnot(length(reps)==3)
  old <- par(no.readonly=TRUE); on.exit(par(old))
  par(mfrow=c(3,3), mar=c(.5,4.1,2.4,.8), oma=c(2.1,0,2,0),
      cex=1, cex.axis=.85, cex.lab=.95, mgp=c(2.4,.7,0), tcl=-.25)
  for (b in reps) for (n in sizes) {
    if(b==tail(reps,1)) par(mar=c(3.5,4.1,2.4,.8))
    v <- view; v$replication <- b
    id <- sprintf('Rep %d',b); v$pointer_panels <- id
    row <- fs[fs$replication==b & fs$n_reference==as.integer(n),]
    fallback <- tolower(as.character(row$fallback))=='true'
    # Replace the helper's title only; all PIPs, CS memberships and pointers
    # are drawn directly from the saved fit for this replication and size.
    panel_title <- function(id,title) {
      title <- sub('RSparsePro | ', '', title, fixed=TRUE)
      mtext(paste0(id,'; ',gsub(' | ','; ',title,fixed=TRUE),if(fallback)' *' else ''),
            side=3,line=.8,adj=0,font=2,cex=.94)
    }
    env <- environment(case_pip_panel)
    saved <- get('panel_title',env)
    assign('panel_title',panel_title,env)
    tryCatch(case_pip_panel(v,id,'RSparsePro',n,show_x=b==tail(reps,1)),
             finally=assign('panel_title',saved,env))
  }
  mtext(sprintf('APOE; RSparsePro; replications %d-%d',min(reps),max(reps)),
        side=3,outer=TRUE,line=.6,font=2,cex=1.15)
  mtext('Pointers: A rs429358; B rs7412; C rs35136575; D rs5112.   * Native single-effect fallback.',
        side=1,outer=TRUE,line=.8,cex=.86)
}

write_pdf <- function(name, reps) {
  pdf(file.path(out,name),width=16,height=9.8,pointsize=15,useDingbats=FALSE)
  tryCatch(for(start in seq(1,length(reps),by=3)) draw_replicates(reps[start+(0:2)]),
           finally=dev.off())
}
write_pdf('APOE-RSparsePro-first6-replications.pdf',1:6)
write_pdf('APOE-RSparsePro-all30-replications.pdf',1:30)
for (start in c(1,4)) {
  png(file.path(out,sprintf('APOE-RSparsePro-replications-%02d-%02d.png',start,start+2)),
      width=16,height=9.8,units='in',res=120,pointsize=15)
  tryCatch(draw_replicates(start+(0:2)),finally=dev.off())
}
counts <- reshape(fs[c('replication','n_reference','n_cs','fallback')],
                  idvar='replication',timevar='n_reference',direction='wide')
counts <- counts[order(counts$replication),]
write.table(counts,file.path(out,'APOE-RSparsePro-CS-counts-by-replication.tsv'),
            sep='\t',row.names=FALSE,quote=FALSE)
print(xtabs(n_cs~replication+n_reference,subset(fs,replication<=6)))
print(xtabs(~n_cs+n_reference,fs))
cat('Saved first-six and all-30 PDFs; original manuscript and figures unchanged.\n')

file.copy(file.path(out,'APOE-RSparsePro-first6-replications.pdf'),file.path(root,'tex/figures/APOE-RSparsePro-first6-replications.pdf'),overwrite=TRUE)
