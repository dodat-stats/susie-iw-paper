# Run from the bundle directory or the portable reports directory.
source('report_functions.R')
a<-commandArgs(trailingOnly=TRUE)
if(length(a)!=2L) stop('Usage: Rscript plot_saved.R LOCUS 1|2|3|4|5|all|stability|variance')
root<-if(dir.exists('reports/data')) 'reports' else '.'
locus<-a[1];d<-readRDS(file.path(root,'data',locus,'pip_array.rds'))
s<-readRDS(file.path(root,'data',locus,'stability.rds'))
kind<-a[2];destination<-file.path(root,paste0(locus,'_',kind,'.pdf'))
pdf(destination,width=14,height=10)
tryCatch({
  if(kind=='stability') plot_stability(d,s)
  else if(kind=='variance') plot_variance_comparison(d,s)
  else for(rep in if(kind=='all') seq_len(dim(d$pip)[2]) else as.integer(kind)) plot_replicate(d,rep)
},finally=dev.off())
cat('Saved',destination,'\n')
