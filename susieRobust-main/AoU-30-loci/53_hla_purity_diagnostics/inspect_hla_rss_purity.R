# Run from ~/ldl_hla64/insample. Reads saved fit and LD; never calls a fitter.
source('analysis_config.R')
source('fit_models.R')
source('purity_core.R')
stopifnot('HLA_LDL' %in% available_loci,fit_settings$coverage==.95,
          fit_settings$min_abs_corr==.5)
root<-trimws(readLines('run_root.txt',warn=FALSE)[1])
message('Reading saved in-sample inputs; no fitting.')
item<-load_locus('HLA_LDL')
rel<-paste0('fits/',fit_run_id,'/HLA_LDL/in_sample_adjusted_RSS.rds')
path<-rel
if(!file.exists(path))path<-fetch(paste0(root,'/',rel))
record<-readRDS(path)
stopifnot(record$status=='converged',record$method=='RSS',record$panel=='in_sample_adjusted',
          identical(record$variant_ids,item$variants$variant_id),
          identical(record$signature,fit_signature(item$meta,'in_sample_adjusted')))
message('Reading saved adjusted LD (checksummed).')
R<-read_matrix(item$meta$matrices$in_sample_adjusted)
out<-file.path('purity_diagnostics','HLA_LDL');dir.create(out,recursive=TRUE,showWarnings=FALSE)
write_tsv<-function(x,path) {
  write.table(x,paste0(path,'.partial'),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
  stopifnot(file.rename(paste0(path,'.partial'),path))
}
checkpoint<-function(x)write_tsv(x,file.path(out,'candidate_purity_progress.tsv'))
tab<-candidate_purity(record$fit,R,record$variant_ids,coverage=fit_settings$coverage,
                      threshold=fit_settings$min_abs_corr,checkpoint=checkpoint)
write_tsv(tab,file.path(out,'HLA_RSS_candidate_purity.tsv'))
jsonlite::write_json(list(locus='HLA_LDL',fit_signature=record$signature,
  fit_sha256=sha(path),ld_sha256=item$meta$matrices$in_sample_adjusted$sha256,
  n_variants=ncol(R),coverage=fit_settings$coverage,min_abs_corr=fit_settings$min_abs_corr,
  exact_pairwise=TRUE,refitted=FALSE,original_reported_cs=length(record$fit$sets[['cs']]),
  recomputed_reported_cs=sum(tab$expected_reported),susieR=as.character(packageVersion('susieR'))),
  file.path(out,'provenance.json'),auto_unbox=TRUE,pretty=TRUE)
print(tab,row.names=FALSE)
message('DONE: ',normalizePath(file.path(out,'HLA_RSS_candidate_purity.tsv')))
message('No saved fits or LD files were changed. Only the small diagnostic outputs were created.')
