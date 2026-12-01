`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
iteration_summary <- function(fit,method) {
  empty<-list(n_iter=NA_integer_,n_iter_total=NA_integer_,n_iter_fallback=NA_integer_,
    n_initializations=NA_integer_,n_failed_initializations=NA_integer_,iteration_count_complete=FALSE)
  if(is.null(fit)) return(empty)
  count<-function(x) {
    if(is.null(x)||length(x)!=1L||!is.numeric(x)||!is.finite(x)||x<0||x!=floor(x)) return(NA_integer_)
    as.integer(x)
  }
  if(method=='RSS') {
    n<-count(fit$niter)
    return(list(n_iter=n,n_iter_total=n,n_iter_fallback=0L,n_initializations=1L,
      n_failed_initializations=0L,iteration_count_complete=!is.na(n)))
  }
  # The public IW niter can describe a later SER fallback. Preserve the selected
  # IW posterior's iteration count separately from all starts and the fallback.
  d<-fit$diagnostics;n<-count(d$posterior$iterations)
  fallback<-if(isTRUE(d$fallback$used)) count(d$fallback$iterations) else 0L
  h<-d$multistart$history;initializations<-count(d$multistart$n_initializations)
  if(is.null(initializations)||is.na(initializations)) initializations<-if(is.data.frame(h)) nrow(h) else NA_integer_
  history_ok<-is.data.frame(h)&&!is.na(initializations)&&nrow(h)==initializations&&'iterations' %in% names(h)
  counts<-if(history_ok) vapply(h$iterations,count,integer(1)) else integer()
  complete<-history_ok&&length(counts)>0L&&all(!is.na(counts))&&!is.na(fallback)
  total<-if(complete) as.integer(sum(counts)+fallback) else NA_integer_
  failed<-if(history_ok&&'error' %in% names(h)) sum(!is.na(h$error)&nzchar(h$error)) else NA_integer_
  list(n_iter=n,n_iter_total=total,n_iter_fallback=fallback,n_initializations=initializations,
    n_failed_initializations=as.integer(failed),iteration_count_complete=complete)
}
compact <- function(x,p) {
  if(is.matrix(x)&&identical(dim(x),c(as.integer(p),as.integer(p)))) return(NULL)
  if(!is.list(x)) return(x)
  attrs<-attributes(x);y<-lapply(x,function(v) compact(v,p));attributes(y)<-attrs;y
}
cs_table <- function(fit,variants,keep) {
  empty<-data.frame(CS=character(),component=integer(),variant_index=integer(),variant_id=character(),
    position=integer(),PIP=double(),component_probability=double(),min_abs_corr=double())
  sets<-fit$sets[['cs']] %||% list()
  if(!length(sets)) return(empty)
  do.call(rbind,lapply(seq_along(sets),function(i) {
    j<-sets[[i]];component<-(fit$sets$cs_index %||% seq_along(sets))[i]
    purity<-fit$sets$purity
    minimum<-if(!is.null(purity)&&'min.abs.corr' %in% colnames(purity)) purity[i,'min.abs.corr'] else NA_real_
    data.frame(CS=(names(sets) %||% paste0('CS',seq_along(sets)))[i],component=component,
      variant_index=keep[j],variant_id=variants$variant_id[keep[j]],position=variants$position[keep[j]],
      PIP=fit$pip[j],component_probability=if(!is.null(fit$alpha)) fit$alpha[component,j] else NA_real_,min_abs_corr=minimum)
  }))
}
