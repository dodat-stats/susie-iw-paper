# Save the exact full-support RSS alpha and regional PVE without refitting.
source('analysis_config.R');source('fit_models.R');source('regional_pve_core.R')
a <- commandArgs(trailingOnly=TRUE);stopifnot(length(a)==1L,a %in% available_loci)
locus <- a;root <- trimws(readLines('run_root.txt',warn=FALSE)[1])
item <- load_locus(locus);records <- read_saved_records(item)
r <- records[['in_sample_adjusted_RSS']]
stopifnot(identical(r$status,'converged'),identical(r$variant_ids,item$variants$variant_id))
f <- r$fit;ids <- r$variant_ids;alpha <- f$alpha
stopifnot(is.matrix(alpha),ncol(alpha)==length(ids),!anyDuplicated(ids),
          all(is.finite(alpha)),all(alpha>=0 & alpha<=1),max(abs(rowSums(alpha)-1))<1e-8)
cs <- f$sets[['cs']] %||% list();effects <- as.integer(f$sets$cs_index)
stopifnot(length(cs)==length(effects),!anyDuplicated(effects),all(effects>=1L & effects<=nrow(alpha)))
colnames(alpha) <- ids
reference <- list(variant_ids=ids,alpha=alpha,retained_effects=effects,
  reported_cs=lapply(cs,function(j) ids[j]),original_pip=f$pip,status=r$status,signature=r$signature)
R <- read_matrix(item$meta$matrices$in_sample_adjusted)
value <- regional_pve(f,R,item$a$v)
pve <- data.frame(locus=locus,n_samples=item$meta$n_samples,n_variants=length(ids),
                  n_reported_cs=length(cs),as.list(value),check.names=FALSE)
out <- file.path('baseline_exports',locus);dir.create(out,recursive=TRUE,showWarnings=FALSE)
saveRDS(reference,file.path(out,'silver_reference.rds'),compress='xz')
write.table(pve,file.path(out,'regional_pve.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(item$variants,file.path(out,'variants.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(item$a,file.path(out,'associations.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
jsonlite::write_json(list(locus=locus,status='complete',reference_method='in_sample_adjusted_RSS',
  p=length(ids),n_reported_cs=length(cs),full_support_alpha=TRUE,signature=r$signature),
  file.path(out,'complete.json'),auto_unbox=TRUE,pretty=TRUE)
cat('Exported full-support alpha and posterior regional PVE:',locus,'\n')
