root <- normalizePath('.')
out <- file.path(root,'output/pdf/ldl_simulation_matched_update')
source(file.path(root,'susieRobust-main/AoU-30-loci/32_apoe_local_figure/local_figure_helpers.R'))
convert <- function(locus,name,view) {
 folder <- file.path(root,'AoU-results/LDL/simulation-matched',paste0(name,'_plot_data'),'plot_data',locus)
 sf <- file.path(root,'AoU-results/LDL/simulation-matched',paste0(name,'_summary'))
 meta <- jsonlite::fromJSON(file.path(folder,'metadata.json'))
 v <- read.delim(file.path(folder,'variants.tsv'),stringsAsFactors=FALSE)
 p <- read.delim(gzfile(file.path(folder,'pips.tsv.gz')),check.names=FALSE)
 cs <- read.delim(gzfile(file.path(folder,'credible_sets.tsv.gz')))
 fs <- read.delim(file.path(sf,'fit_summary.tsv'),check.names=FALSE)
 st <- read.delim(file.path(sf,'stability.tsv'))
 stopifnot(identical(v$variant_id,view$case$d$variants$variant_id),identical(p$variant_id,v$variant_id))
 methods <- c('RSS','IW','RSparsePro');sizes<-c('5000','1500','500');reps<-as.character(1:30)
 dims<-list(variant_id=v$variant_id,replication=reps,n_reference=sizes,method=methods)
 P<-array(NA_real_,lengths(dims),dims)
 fields<-list()
 for(f in c('n_cs','eta0','lambda','status')) fields[[f]]<-array(if(f=='status')NA_character_ else NA_real_,lengths(dims[-1]),dims[-1])
 for(m in methods) for(n in sizes) for(b in reps) {
  P[,b,n,m]<-p[[sprintf('rep%03d_n%s_%s',as.integer(b),n,m)]]
  r<-fs[fs$replication==as.integer(b)&fs$n_reference==as.integer(n)&fs$method==m,]
  stopifnot(nrow(r)==1)
  for(f in names(fields))fields[[f]][b,n,m]<-r[[f]]
 }
 baseline<-sapply(methods,function(m)p[[paste0('rep000_n0_',m)]])
 rownames(baseline)<-v$variant_id
 keep<-apply(is.finite(P),1,all)&apply(is.finite(baseline),1,all)
 stopifnot(sum(keep)==meta$p_common)
 d<-list(locus=locus,variants=v,pip=P,baseline_pip=baseline,cs_members=cs[cs$replication>0,],fit_summary=fs[fs$replication>0,])
 for(f in names(fields)) d[[f]]<-fields[[f]]
 c<-view$case;c$d<-d;c$p<-nrow(v);c$B<-30L;c$J<-sum(keep);c$keep<-keep;c$methods<-methods;c$reps<-reps;c$sizes<-sizes;c$baseline<-'RSS'
 c$baseline_cs<-cs[cs$replication==0,];c$baseline_summary<-fs[fs$replication==0,]
 c$distances<-data.frame(n_reference=st$n_reference,method=st$method,replication=as.character(st$replication),rmse=st$rmse_rss,l2=st$rmse_rss*sqrt(sum(keep)))
 rows<-list()
 for(m in methods)for(n in sizes){
  z<-st[st$method==m&st$n_reference==as.integer(n),]
  rows[[length(rows)+1]]<-data.frame(method=m,n_reference=as.integer(n),n_replications=30,n_variants=sum(keep),variance_denominator=29,mean_n_cs=mean(fields$n_cs[,n,m]),vector_variance=z$variance_sum[1],mean_snp_variance=z$variance_mean[1],mean_rmse=mean(z$rmse_rss),baseline='RSS')
 }
 c$summary<-do.call(rbind,rows)
 # Annotations and leader-line placement are reused; no old PIPs or counts are used.
 stopifnot(identical(c$annotations$variant_id,v$variant_id[c$annotations$variant_index]))
 view$case<-c;view$interval_summary<-case_interval_summary(c);view$replication<-1L
 saveRDS(view,file.path(out,paste0(locus,'_view.rds')))
 write.table(view$interval_summary,file.path(out,paste0(locus,'_intervals.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
 write.table(data.frame(c$annotations,PIP_RSS=baseline[c$annotations$variant_index,'RSS'],PIP_IW=baseline[c$annotations$variant_index,'IW'],PIP_RP=baseline[c$annotations$variant_index,'RSparsePro']),file.path(out,paste0(locus,'_annotations.tsv')),sep='\t',row.names=FALSE,quote=TRUE)
 print(c$summary)
}
convert('APOE_LDL','ldl_apoe30_sim_matched',readRDS('output/pdf/ldl_rsparsepro_manuscript/APOE_three_method_figure_data.rds'))
convert('APOB_LDL','ldl_apob30_sim_matched',readRDS('output/pdf/ldl_case_studies30_literature/selected_views.rds')$APOB_LDL)
