# Use the frozen v9 RSS code and public susieR interface; change only L.
source('v9_fit.R')

fit_ser <- function(v,R,N,panel,cfg) {
  cfg$L_max <- 1L
  fit_model('RSS',v,R,N,panel,cfg)
}

fallback_audit <- function(x,tab,job) {
  a <- job$fallback_audit
  if(is.null(a)) return(list(fallback_validation_method=NA_character_,
    fallback_validation_passed=NA,fallback_validation_pip_max_abs=NA_real_))
  old <- read.delim(a$pip,check.names=FALSE)
  stopifnot(identical(as.integer(old$study_variant_index),as.integer(tab$study_variant_index)))
  difference <- max(abs(old$pip-x$pip))
  canonical <- function(sets) sort(unname(vapply(sets,function(s) paste(sort(as.integer(unlist(s))),collapse=','),character(1))))
  old_sets <- read_json(a$sets)$study_sets
  new_sets <- lapply(x$sets$cs %||% list(),function(s) tab$study_variant_index[s])
  same_sets <- identical(canonical(old_sets),canonical(new_sets))
  # An audit discrepancy is recorded, not used to change the new SER fit.
  list(fallback_validation_method=a$method,
       fallback_validation_passed=isTRUE(difference<=a$tolerance && same_sets),
       fallback_validation_pip_max_abs=difference,fallback_validation_sets_identical=same_sets)
}

main_ser <- function() {
  .libPaths(c(Sys.getenv('RCC_R_LIBRARY'),.libPaths()))
  source('r_environment.R');check_r_environment()
  job_path <- commandArgs(trailingOnly=TRUE)[1];job <- read_json(job_path)
  config <- read_json('config.json');cfg <- config$fitting
  stopifnot(identical(unlist(job$methods_to_run),'SER'),config$ser$L==1)
  tab <- read.delim(job$truth,check.names=FALSE);R <- load_ld(job$ld,job$p)
  stopifnot(identical(as.integer(tab$variant_index),seq_len(job$p)-1L),all(is.finite(tab$v)),
    max(abs(tab$Z-sqrt(job$N)*tab$v))<1e-9,!anyDuplicated(tab$study_variant_index))
  method <- 'SER';d <- file.path(job$output,method);dir.create(d,recursive=TRUE,showWarnings=FALSE)
  set.seed(job$seeds[[method]]);warnings <- character();started <- proc.time()[3]
  ans <- tryCatch(withCallingHandlers({
    x <- fit_ser(tab$v,R,job$N,job$identifiers$panel,cfg)
    stopifnot(x$L==1L,length(x$pip)==job$p,all(is.finite(x$pip)),
      all(x$pip>=0 & x$pip<=1),length(x$sets$cs %||% list())<=1L);x
  },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
  elapsed <- unname(proc.time()[3]-started);fail <- inherits(ans,'error')
  status <- if(fail) 'error' else if(isTRUE(ans$converged)) 'converged' else 'nonconverged'
  # Save only posterior summaries: no p-by-p matrices can enter the record.
  keep <- c('alpha','mu','mu2','V','sigma2','pip','sets','L','niter','elbo','converged')
  fit <- if(fail) NULL else ans[intersect(names(ans),keep)]
  elbo <- fit$elbo %||% numeric();iterations <- fit$niter %||% NA_integer_
  audit <- if(fail) list() else fallback_audit(fit,tab,job)
  row <- c(job$identifiers,list(method=method,status=status,reported_convergence=status,
    N=job$N,N_ref=job$N_ref,p=job$p,p_study=job$p_study,model_L=1L,
    n_cs=if(fail) NA_integer_ else length(fit$sets$cs %||% list()),
    elapsed_seconds=elapsed,timing_scope='model_fitting_and_CS_construction; excludes input_loading_output_writing_and_validation',
    convergence_basis='RSS_absolute_ELBO',convergence_tol=cfg$rss_tol,max_iter=cfg$rss_max_iter,
    niter=iterations,reached_iteration_cap=if(is.na(iterations)) NA else iterations>=cfg$rss_max_iter,
    last_elbo_change=if(length(elbo)>1) tail(diff(elbo),1) else NA_real_,
    elbo_initial=head(elbo,1) %||% NA_real_,elbo_final=tail(elbo,1) %||% NA_real_,
    rss_ridge=0,lambda_used=0,lambda=0,lambda_estimation_seconds=0,fallback_single_effect=FALSE,
    warnings=paste(unique(warnings),collapse=' | '),error=if(fail) conditionMessage(ans) else ''),audit)
  write_json(row,file.path(d,'summary.json'))
  if(!fail) {
    write.table(data.frame(variant_index=seq_len(job$p)-1L,study_variant_index=tab$study_variant_index,pip=fit$pip),
      file.path(d,'pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
    write_json(list(indexing='zero-based panel indices; study_sets use full-study indices',
      sets=unname(lapply(fit$sets$cs %||% list(),function(x) as.list(as.integer(x)-1L))),
      study_sets=unname(lapply(fit$sets$cs %||% list(),function(x) as.list(as.integer(tab$study_variant_index[x]))))),
      file.path(d,'credible_sets.json'))
  }
  saveRDS(list(summary=row,study_variant_indices=tab$study_variant_index,fit=fit),file.path(d,'result.rds'),compress='gzip')
  files <- list.files(d,recursive=TRUE);stopifnot(!any(grepl('\\.(bin|npz|trees)$',files)))
  commit(d,files,status)
  args <- c('storage.py','checkpoint','--job',job_path,'--method',method)
  if(system2(job$python,vapply(args,shQuote,character(1)))!=0L) stop('Could not publish durable checkpoint')
  cat('Saved',method,status,'seconds',elapsed,'iterations',iterations,'\n');flush.console()
}
if(sys.nframe()==0L) main_ser()
