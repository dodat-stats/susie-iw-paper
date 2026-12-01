source('report_functions.R')
source('pilot_statistics.R')
e<-readj('experiment.json');out<-'reports';dir.create(out,showWarnings=FALSE)
all_fits<-list();all_cs<-list();all_variant<-list();all_locus<-list();all_comparison<-list();data<-list();stats<-list()
common<-list();issues<-if(file.exists('preparation_issues.json')) readj('preparation_issues.json') else list()
for(locus in unlist(e$loci)) {
  if(!file.exists(file.path('inputs',locus,'meta.json')) || !is.null(issues[[locus]])) {
    missing<-expand.grid(locus=locus,replication=seq_len(e$replications),
                        n_reference=unlist(e$reference_sizes),method=c('RSS','IW'),stringsAsFactors=FALSE)
    missing$status<-'not_prepared';missing$error<-issues[[locus]] %||% 'Inputs have not been prepared'
    all_fits[[locus]]<-missing
    next
  }
  d<-read_locus_results(e,locus);s<-stability_statistics(d);data[[locus]]<-d;stats[[locus]]<-s
  all_fits[[locus]]<-d$fit_summary;all_cs[[locus]]<-d$cs_members
  all_variant[[locus]]<-s$variant;all_locus[[locus]]<-s$locus;all_comparison[[locus]]<-s$comparison
  dest<-file.path(out,'data',locus);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  for(f in c('variants.tsv','associations.tsv','meta.json','baseline_pip.tsv','baseline_cs.tsv','baseline_summary.tsv')) {
    from<-file.path('inputs',locus,f);if(file.exists(from)) file.copy(from,file.path(dest,f),overwrite=TRUE)
  }
  # No LD, genotypes, or participant IDs are included in this portable object.
  atomic_rds(d,file.path(dest,'pip_array.rds'));atomic_rds(s,file.path(dest,'stability.rds'))
  common[[locus]]<-common_statistics(d);atomic_rds(common[[locus]],file.path(dest,'common_statistics.rds'))
  png(file.path(dest,'pip_stability.png'),width=2100,height=1500,res=170)
  tryCatch(plot_stability(d,s),finally=dev.off())
}
bind_fill<-function(items) {
  items<-Filter(Negate(is.null),items)
  if(!length(items)) return(data.frame())
  columns<-unique(unlist(lapply(items,names)))
  do.call(rbind,lapply(items,function(x) {for(n in setdiff(columns,names(x))) x[[n]]<-NA;x[,columns,drop=FALSE]}))
}
fits<-bind_fill(all_fits)
write_tsv(fits,file.path(out,'fit_summary.tsv'))
write_tsv(do.call(rbind,all_cs),file.path(out,'cs_members.tsv.gz'),TRUE)
write_tsv(do.call(rbind,all_variant),file.path(out,'variant_stability.tsv.gz'),TRUE)
write_tsv(do.call(rbind,all_locus),file.path(out,'locus_stability.tsv'))
write_tsv(do.call(rbind,all_comparison),file.path(out,'pip_variance_comparison.tsv.gz'),TRUE)
for(key in c('summary','distance','variance'))
  write_tsv(bind_fill(lapply(common,`[[`,key)),file.path(out,paste0('common_',key,'.tsv.gz')),TRUE)
write_tsv(data.frame(locus=names(issues),error=unlist(issues),row.names=NULL),file.path(out,'preparation_issues.tsv'))
for(kind in c('stability_overview','replicate01','pip_variance')) {
  pdf(file.path(out,paste0(kind,'.pdf')),width=if(kind=='pip_variance') 12 else 14,height=if(kind=='pip_variance') 4.6 else 10)
  tryCatch(for(locus in unlist(e$loci)) {
    if(is.null(data[[locus]])) {layout(1);plot.new();title(locus);text(.5,.5,'Not prepared; see fit_summary.tsv');next}
    if(kind=='stability_overview') plot_stability(data[[locus]],stats[[locus]])
    else if(kind=='replicate01') plot_replicate(data[[locus]],1)
    else plot_variance_comparison(data[[locus]],stats[[locus]])
  },finally=dev.off())
}
pdf(file.path(out,'pilot_overview.pdf'),width=15,height=4.8)
tryCatch(for(locus in unlist(e$loci)) {
  if(is.null(data[[locus]])) {layout(1);plot.new();title(locus);text(.5,.5,'Not prepared');next}
  plot_pilot_summary(data[[locus]],common[[locus]])
},finally=dev.off())
for(f in c('report_functions.R','pilot_statistics.R','plot_saved.R','experiment.json','REPORTS_README.txt','inspect_replicates_R.ipynb')) file.copy(f,file.path(out,f),overwrite=TRUE)
if(file.exists('results/sample_plan.tsv')) file.copy('results/sample_plan.tsv',file.path(out,'sample_plan.tsv'),overwrite=TRUE)
cat('Reports updated. Expected fits:',nrow(fits),'\n')
print(table(fits$status))
