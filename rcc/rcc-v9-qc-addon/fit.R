# Preserve the original v9 RSS implementation; only its input SNP subset changes.
source('v9_fit.R')
source('qc.R')

main_qc <- function() {
  .libPaths(c(Sys.getenv('RCC_R_LIBRARY'),.libPaths()))
  source('r_environment.R');check_r_environment()
  job_path <- commandArgs(trailingOnly=TRUE)[1];job <- read_json(job_path)
  config <- read_json('config.json');cfg <- config$fitting
  tab <- read.delim(job$truth,check.names=FALSE);R <- load_ld(job$ld,job$p)
  stopifnot(identical(as.integer(tab$variant_index),seq_len(job$p)-1L),all(is.finite(tab$v)),
    max(abs(tab$Z-sqrt(job$N)*tab$v))<1e-9,!anyDuplicated(tab$study_variant_index))
  for(method in unlist(job$methods_to_run)) {
    stopifnot(method %in% c('DENTIST + RSS','DENTIST-S + RSS'))
    d <- file.path(job$output,method);dir.create(d,recursive=TRUE,showWarnings=FALSE)
    set.seed(job$seeds[[method]]);warnings <- character();started <- proc.time()[3]
    cat('Fitting',method,'\n');flush.console()
    ans <- tryCatch(withCallingHandlers({
      x <- fit_qc_rss(method,tab,R,job,cfg,config$qc,d)
      stopifnot(length(x$pip)==job$p,all(is.finite(x$pip)),all(x$pip>=0 & x$pip<=1));x
    },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
    elapsed <- unname(proc.time()[3]-started);fail <- inherits(ans,'error')
    status <- if(fail) 'error' else if(isTRUE(ans$qc_no_variants)) 'qc_filtered' else if(isTRUE(ans$converged)) 'converged' else 'nonconverged'
    # Whitelist posterior summaries: neither full nor filtered LD can be archived.
    keep_fields <- c('alpha','mu','mu2','V','sigma2','pip','sets','L','niter','elbo','converged',
      'qc_keep','qc_n_retained','qc_n_removed','qc_causal_removed','qc_elapsed_seconds',
      'rss_elapsed_seconds','rss_fitted','qc_no_variants','slalom')
    fit <- if(fail) NULL else ans[intersect(names(ans),keep_fields)]
    elbo <- fit$elbo %||% numeric();iterations <- fit$niter %||% NA_integer_
    row <- c(job$identifiers,list(method=method,status=status,reported_convergence=status,
      N=job$N,N_ref=job$N_ref,p=job$p,p_study=job$p_study,
      model_L=fit$L %||% NA_integer_,n_cs=if(fail) NA_integer_ else length(fit$sets$cs %||% list()),
      elapsed_seconds=elapsed,timing_scope='QC plus RSS fitting plus CS construction; excludes initial inputs and final archive output',
      qc_elapsed_seconds=fit$qc_elapsed_seconds %||% NA_real_,rss_elapsed_seconds=fit$rss_elapsed_seconds %||% NA_real_,
      rss_fitted=if(fail) NA else fit$rss_fitted,
      qc_n_removed=fit$qc_n_removed %||% NA_integer_,qc_n_retained=fit$qc_n_retained %||% NA_integer_,
      qc_causal_removed=fit$qc_causal_removed %||% NA_integer_,
      slalom_eligible=fit$slalom$slalom_eligible %||% NA,
      slalom_suspicious=fit$slalom$slalom_suspicious %||% NA,
      slalom_any_outlier=fit$slalom$slalom_any_outlier %||% NA,
      slalom_max_abf_pip=fit$slalom$max_abf_pip %||% NA_real_,
      slalom_nonlead_undefined_tests=fit$slalom$n_nonlead_undefined_tests %||% NA_integer_,
      convergence_basis='RSS_absolute_ELBO',convergence_tol=cfg$rss_tol,max_iter=cfg$rss_max_iter,
      niter=iterations,reached_iteration_cap=if(is.na(iterations)) NA else iterations>=cfg$rss_max_iter,
      last_elbo_change=if(length(elbo)>1) tail(diff(elbo),1) else NA_real_,
      elbo_initial=head(elbo,1) %||% NA_real_,elbo_final=tail(elbo,1) %||% NA_real_,
      rss_ridge=0,lambda_used=0,fallback_single_effect=FALSE,
      warnings=paste(unique(warnings),collapse=' | '),error=if(fail) conditionMessage(ans) else ''))
    # QC may succeed even if RSS subsequently errors. Preserve those flags/counts.
    selection_path <- file.path(d,'qc_selection.tsv')
    if(file.exists(selection_path)) {
      sel <- read.delim(selection_path)
      row$qc_n_removed <- sum(!sel$retained);row$qc_n_retained <- sum(sel$retained)
      row$qc_causal_removed <- sum(sel$causal==1 & !sel$retained)
    }
    flag_path <- file.path(d,'qc_statistics.locus.json')
    if(file.exists(flag_path)) {
      flag <- read_json(flag_path)
      row$slalom_eligible <- flag$slalom_eligible
      row$slalom_suspicious <- flag$slalom_suspicious %||% NA
      row$slalom_any_outlier <- flag$slalom_any_outlier
      row$slalom_max_abf_pip <- flag$max_abf_pip
      row$slalom_nonlead_undefined_tests <- flag$n_nonlead_undefined_tests
    }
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
    files <- list.files(d,recursive=TRUE);stopifnot(!any(grepl('\\.bin$',files)))
    commit(d,files,status)
    args <- c('storage.py','checkpoint','--job',job_path,'--method',method)
    if(system2(job$python,vapply(args,shQuote,character(1)))!=0L) stop('Could not publish durable checkpoint')
    cat('Saved',method,status,'seconds',elapsed,'\n');flush.console();rm(ans,fit);gc(verbose=FALSE)
  }
}
if(sys.nframe()==0L) main_qc()
