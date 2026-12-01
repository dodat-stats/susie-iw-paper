candidate_purity <- function(fit,R,ids,coverage=.95,threshold=.5,checkpoint=NULL) {
  stopifnot(is.matrix(fit$alpha),is.matrix(R),ncol(fit$alpha)==length(ids),
            nrow(R)==length(ids),ncol(R)==length(ids),!anyDuplicated(ids),
            all(is.finite(fit$alpha)),max(abs(rowSums(fit$alpha)-1))<1e-8)
  if(!is.null(fit$null_index) && fit$null_index>0) stop('Unexpected null-weight column')
  status<-getFromNamespace('in_CS','susieR')(fit$alpha,coverage)
  cs<-lapply(seq_len(nrow(status)),function(i)which(status[i,]!=0))
  eligible<-if(is.numeric(fit$V)) fit$V>1e-9 else rep(TRUE,length(cs))
  stopifnot(length(eligible)==length(cs))
  duplicate<-duplicated(cs)
  reported<-as.integer(fit$sets$cs_index)
  get_purity<-getFromNamespace('get_purity','susieR')
  result<-list()
  for(i in seq_along(cs)) {
    j<-cs[[i]]
    message(format(Sys.time(),'%H:%M:%S'),' L',i,': exact purity over ',length(j),' SNPs START')
    # Supplying the entire saved Xcorr gives exact pairwise values, no SNP sampling.
    values<-get_purity(j,X=NULL,Xcorr=R,squared=FALSE,n=ncol(R))
    keep<-eligible[i] && !duplicate[i] && values[1]>=threshold
    result[[i]]<-data.frame(component=paste0('L',i),candidate_size=length(j),
      posterior_mass=sum(fit$alpha[i,j]),prior_variance=if(is.numeric(fit$V))fit$V[i] else NA_real_,
      prior_variance_eligible=eligible[i],duplicate=duplicate[i],
      min_abs_r=values[1],mean_abs_r=values[2],median_abs_r=values[3],
      purity_threshold=threshold,passes_purity=values[1]>=threshold,
      expected_reported=keep,originally_reported=i %in% reported,
      exclusion_reason=if(!eligible[i])'prior_variance' else if(duplicate[i])'duplicate' else if(!keep)'low_purity' else 'retained')
    message('  min |r| = ',format(values[1],digits=8),'; ',result[[i]]$exclusion_reason)
    tab<-do.call(rbind,result)
    if(!is.null(checkpoint))checkpoint(tab)
    invisible(gc())
  }
  stopifnot(identical(which(tab$expected_reported),sort(reported)))
  tab
}
