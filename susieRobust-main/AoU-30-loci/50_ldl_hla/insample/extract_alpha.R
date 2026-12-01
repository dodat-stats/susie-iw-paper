# Base R only. No model package, LD matrix, or refitting is required.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
cache <- args[1]; destination <- args[2]
loci <- readLines(file.path(cache,'loci.txt'),warn=FALSE)
stopifnot(length(loci)==2L,!anyDuplicated(loci))
references <- list(); audit <- list()
for(locus in loci) {
  record <- readRDS(file.path(cache,paste0(locus,'.rds')))
  stopifnot(identical(record$status,'converged'),identical(record$method,'RSS'),
            identical(record$panel,'in_sample_adjusted'))
  fit <- record$fit; alpha <- fit$alpha; ids <- record$variant_ids
  stopifnot(is.matrix(alpha),ncol(alpha)==length(ids),!anyDuplicated(ids),
            all(is.finite(alpha)),all(alpha>=0),all(alpha<=1),
            max(abs(rowSums(alpha)-1))<1e-8)
  cs <- fit$sets[['cs']]
  if(is.null(cs)) cs <- list()
  effects <- as.integer(fit$sets$cs_index)
  stopifnot(length(effects)==length(cs),!anyDuplicated(effects),
            all(effects>=1L & effects<=nrow(alpha)))
  for(j in cs) stopifnot(length(j)>0L,all(j>=1L & j<=length(ids)))
  # Keep ALL columns and rows, including mass outside each reported 95% CS.
  # The calculator selects rows using retained_effects, never by CS list position.
  colnames(alpha) <- ids
  references[[locus]] <- list(variant_ids=ids,alpha=alpha,retained_effects=effects,
    reported_cs=lapply(cs,function(j) ids[j]),original_pip=fit$pip,
    status=record$status,signature=record$signature)
  audit[[locus]] <- data.frame(locus=locus,p=length(ids),alpha_rows=nrow(alpha),
    n_reported_cs=length(cs),max_row_sum_error=max(abs(rowSums(alpha)-1)),
    retained_effects=paste(effects,collapse=','))
}
result <- list(schema='ldl-silver-reference-v1',reference_method='in_sample_adjusted_RSS',
               scope='reported purity-filtered single effects; full SNP support',
               references=references)
saveRDS(result,paste0(destination,'.partial'),compress='xz')
stopifnot(file.rename(paste0(destination,'.partial'),destination))
write.table(do.call(rbind,audit),file.path(dirname(destination),'alpha_audit.tsv'),
            sep='\t',quote=FALSE,row.names=FALSE)
cat('Validated and exported',length(references),'in-sample RSS alpha matrices.\n')
