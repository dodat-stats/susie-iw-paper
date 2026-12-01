`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
.libPaths(c(Sys.getenv('AOU_LDL_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-three',paste0('R-',getRversion()),'library')),.libPaths()))
for(p in c('susieR','susieRobust','jsonlite','digest')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package ',p,'; use the same R environment/library as the completed LDL batch, or run its setup_R.R.')
stopifnot(as.character(packageVersion('susieR'))=='0.16.6',
          as.character(packageVersion('susieRobust'))=='0.0.0.9005')
if(requireNamespace('RhpcBLASctl',quietly=TRUE)) {
  RhpcBLASctl::blas_set_num_threads(4)
  RhpcBLASctl::omp_set_num_threads(4)
}
sha <- function(path) digest::digest(file=path,algo='sha256')
read_json <- function(path) jsonlite::fromJSON(path,simplifyVector=FALSE)
cloud <- function(command,uri=NULL,path=NULL,rel=NULL) {
  args <- c(shQuote('insample_worker.py'),command)
  if(!is.null(uri)) args <- c(args,'--uri',shQuote(uri))
  if(!is.null(path)) args <- c(args,'--path',shQuote(path))
  if(!is.null(rel)) args <- c(args,'--rel',shQuote(rel))
  if(system2(python,args)!=0) stop('Cloud transfer failed')
}
fetch <- function(uri,expected=NULL) {
  dir.create('input-cache',showWarnings=FALSE)
  dest <- file.path('input-cache',paste0(digest::digest(uri,algo='sha256'),'_',basename(uri)))
  if(!file.exists(dest)) {
    cloud('fetch',uri,paste0(dest,'.partial'))
    if(!file.rename(paste0(dest,'.partial'),dest)) stop('Cannot commit input cache')
  }
  if(!is.null(expected)&&sha(dest)!=expected) stop('Input checksum mismatch: ',basename(uri))
  dest
}
read_matrix <- function(meta) {
  f <- fetch(meta$uri,meta$sha256)
  con <- gzfile(f,'rt'); on.exit(close(con))
  values <- scan(con,quiet=TRUE)
  p <- as.integer(meta$shape[[1]])
  stopifnot(length(values)==as.double(p)*p,all(is.finite(values)))
  r <- matrix(values,p,p,byrow=TRUE)
  stopifnot(max(abs(r-t(r)))<1e-7,max(abs(diag(r)-1))<1e-6,max(abs(r))<1+1e-6)
  r
}
get_sets <- function(fit,R) {
  # Recompute exact purity against the supplied, unshrunk LD, including single CSs.
  fit$sets <- susieR::susie_get_cs(fit,Xcorr=R,coverage=fit_settings$coverage,
    min_abs_corr=fit_settings$min_abs_corr,n_purity=ncol(R))
  fit
}
fit_method <- function(method,v,R,N,benchmark=FALSE) {
  L <- min(fit_settings$L_max,ncol(R)-1L)
  if(method=='RSS') {
    r <- R # RSS without shrinkage or unnecessary dense identity/copies.
    fun <- if('susie_ss' %in% getNamespaceExports('susieR')) susieR::susie_ss else susieR::susie_suff_stat
    fit <- fun(XtX=N*r,Xty=N*v,yty=N,n=N,L=L,standardize=FALSE,
      residual_variance=1,estimate_residual_variance=FALSE,
      scaled_prior_variance=.2,estimate_prior_variance=TRUE,check_prior=FALSE,
      coverage=NULL,max_iter=fit_settings$max_iter,tol=fit_settings$tol)
    fit$pip <- susieR::susie_get_pip(fit);fit$L <- L
    return(get_sets(fit,R))
  }
  if(method=='IW') return(susieRobust::susie_iw(v=v,R0=R,N=N,L=L,
      lambda_min=1e-5,lambda_max=.2,eta0_init=fit_settings$eta0_init,eta0_bounds=c(1,1e8),
      scaled_prior_variance=.2,coverage=fit_settings$coverage,min_abs_corr=fit_settings$min_abs_corr,
      max_iter=fit_settings$max_iter,tol=fit_settings$tol,optimizer_starts=3,
      purity_matrix='R0',ser_fallback=TRUE,partition_ser=FALSE,verbose=FALSE))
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
  attrs <- attributes(x); y <- lapply(x,function(v) compact(v,p));attributes(y) <- attrs;y
}
load_locus <- function(locus_id) {
  m <- read_json(fetch(paste0(root,'/loci/',locus_id,'/complete.json')))
  a <- read.delim(fetch(m$associations$uri,m$associations$sha256),check.names=FALSE)
  variants <- read.delim(fetch(m$variants$uri,m$variants$sha256),check.names=FALSE)
  stopifnot(m$sample_size_convention=='N',identical(a$variant_id,variants$variant_id),nrow(a)==m$n_variants)
  p <- nrow(a)
  if(20*8*as.double(p)^2/1024^3>fit_settings$max_fit_memory_gib) stop('Estimated dense-fit workspace exceeds the 36-GiB HLA budget. Inspect SNP count before changing limits; no automatic thinning or machine upgrade.')
  list(meta=m,a=a,variants=variants)
}
run_one <- function(item,panel,method) {
  m <- item$meta; p <- nrow(item$a)
  if(is.null(m$matrices[[panel]])) stop('Panel is not present in this completed locus: ',panel)
  if(20*8*as.double(p)^2/1024^3>fit_settings$max_fit_memory_gib) stop('Estimated dense-fit workspace exceeds the 36-GiB HLA budget. Inspect SNP count before changing limits; no automatic thinning or machine upgrade.')
  dir <- file.path('fits',fit_run_id,m$locus$id);dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  key <- paste(panel,method,sep='_');dest <- file.path(dir,paste0(key,'.rds'))
  rel <- paste0('fits/',fit_run_id,'/',m$locus$id,'/',key,'.rds')
  signature <- fit_signature(m,panel)
  # Check cloud first as well: results survive moving to an ordinary Jupyter app.
  if(!file.exists(dest)) {
    code <- system2(python,c(shQuote('insample_worker.py'),'exists','--rel',shQuote(rel)),stdout=TRUE)
    if(!is.null(attr(code,'status'))) stop('Could not check saved cloud fit')
    if(identical(trimws(paste(code,collapse='')),'yes')) {
      cloud('fetch',paste0(root,'/',rel),dest)
    }
  }
  if(file.exists(dest)) {
    saved <- readRDS(dest)
    if(saved$signature!=signature) stop('Fit settings/code changed; choose a new fit_run_id')
    if(saved$status!='error') {
      message('Reusing ',key,' (',saved$status,')');return(saved)
    }
    message('Retrying a previously failed fit: ',key)
  }
  invisible(gc())
  R <- read_matrix(m$matrices[[panel]])
  warnings <- character();start <- proc.time()[3]
  answer <- tryCatch(withCallingHandlers(
      fit_method(method,item$a$v,R,m$n_samples,panel=='in_sample_adjusted'),
      warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
  failed <- inherits(answer,'error')
  if(!failed) stopifnot(length(answer$pip)==p,all(is.finite(answer$pip)),all(answer$pip>=0 & answer$pip<=1))
  status <- if(failed) 'error' else if(isTRUE(answer$converged)) 'converged' else 'nonconverged'
  saved <- list(signature=signature,status=status,method=method,panel=panel,
    warnings=unique(warnings),error=if(failed) conditionMessage(answer) else NULL,
    elapsed_seconds=unname(proc.time()[3]-start),
    fit=if(failed) NULL else compact(answer,p),variant_ids=item$variants$variant_id,
    iteration=iteration_summary(if(failed) NULL else answer,method))
  rm(R,answer);invisible(gc())
  saveRDS(saved,paste0(dest,'.partial'));cloud('push',path=paste0(dest,'.partial'),rel=rel)
  if(!file.rename(paste0(dest,'.partial'),dest)) stop('Could not commit local fit')
  saved
}
summary_row <- function(record) {
  fit <- record$fit
  data.frame(panel=record$panel,method=record$method,status=record$status,
    tol=fit_settings$tol,n_iter=record$iteration$n_iter %||% NA_integer_,
    n_iter_total=record$iteration$n_iter_total %||% NA_integer_,
    n_iter_fallback=record$iteration$n_iter_fallback %||% NA_integer_,
    selected_L=fit$selected_L %||% NA_integer_,
    L_max_requested=fit_settings$L_max,
    n_cs=if(is.null(fit)) NA_integer_ else length(fit$sets[['cs']]),
    eta0=fit$eta0 %||% NA_real_,lambda=fit$selected_lambda %||% NA_real_,
    elapsed_seconds=record$elapsed_seconds,error=record$error %||% '',
    warnings=paste(record$warnings,collapse=' | '))
}
plot_record <- function(record,item) {
  if(is.null(record$fit)) {plot.new();title(paste(record$panel,record$method,record$status));return(invisible(NULL))}
  x <- item$variants$position/1e6;f <- record$fit
  plot(x,f$pip,pch=16,cex=.5,col='grey65',ylim=c(0,1),xlab='GRCh38 position (Mb)',ylab='PIP',
       main=paste(if(record$method=='RSS') 'SuSiE-RSS' else 'SuSiE-IW',
                  '| adjusted in-sample LD | CS:',length(f$sets[['cs']])))
  cs <- f$sets[['cs']] %||% list()
  for(i in seq_along(cs)) points(x[cs[[i]]],f$pip[cs[[i]]],pch=16,col=hcl.colors(max(3,length(cs)),'Dark 3')[i])
  abline(v=item$meta$locus$anchor/1e6,lty=3)
  if(record$status!='converged') mtext(record$status,col='red',line=.1)
}

cs_table <- function(record,item) {
  empty <- data.frame(panel=character(),method=character(),CS=character(),variant_id=character(),
                      position=integer(),PIP=double())
  if(is.null(record$fit)||!length(record$fit$sets[['cs']])) return(empty)
  do.call(rbind,lapply(seq_along(record$fit$sets[['cs']]),function(i) {
    j<-record$fit$sets[['cs']][[i]]
    data.frame(panel=record$panel,method=record$method,CS=(names(record$fit$sets[['cs']]) %||% paste0('CS',seq_along(record$fit$sets[['cs']])))[i],
      variant_id=item$variants$variant_id[j],position=item$variants$position[j],PIP=record$fit$pip[j])
  }))
}
plot_association <- function(item) {
  plot(item$variants$position/1e6,pmin(item$a$neg_log10_p,320),pch=16,cex=.5,
    xlab='GRCh38 position (Mb)',ylab='-log10(P), capped at 320',main='Marginal association (same frozen GWAS as screening)')
  abline(v=item$meta$locus$anchor/1e6,lty=3)
}
screen_keys <- function() as.vector(t(outer(panels,methods,paste,sep='_')))
plot_screen <- function(records,item) {
  old<-par(no.readonly=TRUE);on.exit({layout(1);par(old)})
  layout(matrix(c(1,1,2,3),nrow=2,byrow=TRUE),heights=c(1,1))
  par(mar=c(3.8,4.2,2.5,.8),oma=c(1.6,0,1.5,0))
  plot_association(item)
  for(key in screen_keys()) {
    record<-records[[key]]
    if(is.null(record)) {
      plot.new();title(gsub('_',' ',key));text(.5,.5,'Not fitted yet',col='grey45')
    } else plot_record(record,item)
  }
  mtext(paste(item$meta$locus$id,'| N =',item$meta$n_samples,'| covariate-adjusted in-sample LD'),outer=TRUE,side=3,line=.1,cex=.9)
  mtext('Same frozen GWAS and SNPs. Left: SuSiE-RSS; right: SuSiE-IW. CS colors are specific to each fit.',
        outer=TRUE,side=1,line=.2,cex=.65)
}
save_report <- function(records,item) {
  locus_id<-item$meta$locus$id
  out<-file.path('fits',fit_run_id,locus_id);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  records<-records[intersect(screen_keys(),names(records))]
  if(!length(records)) stop('No saved fits available for report')
  tab<-do.call(rbind,lapply(records,summary_row))
  members<-do.call(rbind,lapply(records,cs_table,item=item))
  pips<-item$variants
  for(name in names(records)) if(!is.null(records[[name]]$fit)) pips[[name]]<-records[[name]]$fit$pip
  for(nm in c('summary','cs_members','pip')) {
    value<-switch(nm,summary=tab,cs_members=members,pip=pips)
    write.table(value,file.path(out,paste0(nm,'.tsv')),sep='\t',row.names=FALSE,quote=TRUE)
  }
  pdf(file.path(out,'insample.pdf'),width=12,height=8)
  tryCatch(plot_screen(records,item),finally=dev.off())
  png(file.path(out,'insample.png'),width=1800,height=1200,res=150)
  tryCatch(plot_screen(records,item),finally=dev.off())
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  jsonlite::write_json(fit_settings,file.path(out,'fit_settings.json'),auto_unbox=TRUE,pretty=TRUE)
  files<-c('summary.tsv','cs_members.tsv','pip.tsv','insample.pdf','insample.png','sessionInfo.txt','fit_settings.json')
  for(filename in files) cloud('push',path=file.path(out,filename),
      rel=paste0('fits/',fit_run_id,'/',locus_id,'/',filename))
  invisible(tab)
}

fit_signature <- function(m,panel) {
  # R can change a function body's internal representation on first execution.
  # Hash its source text so cache identity remains stable before/after fitting.
  code <- function(fun) paste(deparse(body(fun),width.cutoff=500L),collapse='\n')
  digest::digest(list(sha('fit_models.R'),sha('susieRobust_0.0.0.9005.tar.gz'),fit_settings,m$associations$sha256,m$matrices[[panel]]$sha256,
      versions=lapply(c('susieR','susieRobust'),packageVersion),
      iw=code(susieRobust::susie_iw),adapter=code(fit_method),purity=code(get_sets)),algo='sha256')
}

read_saved_records <- function(item) {
  m<-item$meta;out<-list()
  for(panel in intersect(panels,names(m$matrices))) for(method in methods) {
    key<-paste(panel,method,sep='_')
    path<-file.path('fits',fit_run_id,m$locus$id,paste0(key,'.rds'))
    if(file.exists(path)) {
      r<-readRDS(path)
      if(r$signature!=fit_signature(m,panel)) stop('Saved fit signature differs; choose a new fit_run_id.')
      out[[key]]<-r
    }
  }
  out
}
launch_one_model <- function(method='RSS',panel='in_sample_adjusted',locus='APOE_LDL') {
  selection<-parse_model_args(c(method,panel,locus))
  # Synchronous fresh process; its large matrix allocations disappear on exit.
  code<-system2(file.path(R.home('bin'),'Rscript'),
    c(shQuote('run_models.R'),shQuote(selection$method),shQuote(selection$panel),shQuote(selection$locus)),
    env=c('OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1','MKL_NUM_THREADS=1','VECLIB_MAXIMUM_THREADS=1'))
  if(code!=0L) stop('Model process failed; inspect its output before continuing.')
  invisible(code)
}
