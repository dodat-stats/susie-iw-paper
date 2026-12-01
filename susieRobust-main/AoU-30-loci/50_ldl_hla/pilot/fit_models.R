`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
.libPaths(c(Sys.getenv('AOU_LDL_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-three',paste0('R-',getRversion()),'library')),.libPaths()))
for(p in c('susieR','susieRobust','jsonlite','digest')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package ',p,'; reuse the R environment/library that completed the previous LDL analyses.')
stopifnot(as.character(packageVersion('susieR'))=='0.16.6',as.character(packageVersion('susieRobust'))=='0.0.0.9005',
          'susie_ss' %in% getNamespaceExports('susieR'))
if(requireNamespace('RhpcBLASctl',quietly=TRUE)) {
  RhpcBLASctl::blas_set_num_threads(4);RhpcBLASctl::omp_set_num_threads(4)
}
sha <- function(path) digest::digest(file=path,algo='sha256')
read_json <- function(path) jsonlite::fromJSON(path,simplifyVector=FALSE)
fit_method <- function(method,v,R,N) {
  L<-min(fit_settings$L_max,ncol(R)-1L)
  if(method=='RSS') {
    fit<-susieR::susie_ss(XtX=N*R,Xty=N*v,yty=N,n=N,L=L,standardize=FALSE,
      residual_variance=1,estimate_residual_variance=FALSE,scaled_prior_variance=.2,
      estimate_prior_variance=TRUE,check_prior=FALSE,coverage=NULL,max_iter=fit_settings$max_iter,tol=fit_settings$tol)
    fit$pip<-susieR::susie_get_pip(fit);fit$L<-L
    fit$sets<-susieR::susie_get_cs(fit,Xcorr=R,coverage=fit_settings$coverage,
      min_abs_corr=fit_settings$min_abs_corr,n_purity=ncol(R))
    return(fit)
  }
  if(method=='IW') return(susieRobust::susie_iw(v=v,R0=R,N=N,L=L,
    lambda_min=1e-5,lambda_max=.2,eta0_init=fit_settings$eta0_init,eta0_bounds=c(1,1e8),
    scaled_prior_variance=.2,coverage=fit_settings$coverage,min_abs_corr=fit_settings$min_abs_corr,
    max_iter=fit_settings$max_iter,tol=fit_settings$tol,optimizer_starts=3,purity_matrix='R0',
    ser_fallback=TRUE,partition_ser=FALSE,verbose=FALSE))
  stop('Unknown method')
}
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
code_fingerprint <- function() {
  code<-function(f) paste(deparse(body(f),width.cutoff=500L),collapse='\n')
  digest::digest(list(files=vapply(c('fit_models.R','analysis_config.R'),sha,character(1)),
    versions=lapply(c('susieR','susieRobust'),packageVersion),settings=fit_settings,
    ss=code(susieR::susie_ss),iw=code(susieRobust::susie_iw)),algo='sha256')
}
read_ld <- function(path,p,expected) {
  if(20*8*as.double(p)^2/1024^3>fit_settings$max_fit_memory_gib) stop('Dense-fit memory estimate exceeds 36 GiB')
  stopifnot(file.info(path)$size==8*as.double(p)^2,sha(path)==expected)
  con<-file(path,'rb');on.exit(close(con))
  values<-readBin(con,'double',n=as.double(p)^2,size=8,endian='little')
  R<-matrix(values,p,p,byrow=TRUE)
  stopifnot(all(is.finite(R)),max(abs(diag(R)-1))<1e-8,max(abs(R-t(R)))<1e-8,max(abs(R))<1+1e-8)
  R
}
write_tab <- function(x,path,gz=FALSE) {
  tmp<-paste0(path,'.partial');con<-if(gz) gzfile(tmp,'wt') else file(tmp,'wt')
  tryCatch(write.table(x,con,sep='\t',quote=TRUE,row.names=FALSE,na='NA'),finally=close(con))
  if(!file.rename(tmp,path)) stop('Cannot commit table')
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
