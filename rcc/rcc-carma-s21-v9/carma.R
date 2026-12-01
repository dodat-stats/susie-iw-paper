# Native CARMA is called unchanged. Truth is used only for post-fit diagnostics.
carma_native <- function(z,R,settings,log_path) {
  args <- settings
  args$source_commit_prefix <- NULL
  args$lambda.list <- list(args$lambda);args$lambda <- NULL
  args$z.list <- list(z);args$ld.list <- list(R)
  args['w.list'] <- list(NULL);args['output.labels'] <- list(NULL)
  con <- file(log_path,'wt');sink(con)
  x <- tryCatch(do.call(CARMA::CARMA,args)[[1L]],finally={sink();close(con)})
  p <- length(z);removed <- sort(unique(as.integer(x$Outliers$Index)))
  stopifnot(all(removed>=1 & removed<=p))
  lines <- grep('This is difference;',readLines(log_path,warn=FALSE),value=TRUE)
  delta <- if(length(lines)) suppressWarnings(as.numeric(sub('".*$','',sub('.*This is difference; ','',tail(lines,1))))) else NA_real_
  threshold <- settings$epsilon.threshold*p
  status <- if(is.na(delta)) 'stopping_unknown' else if(delta<threshold) 'converged' else 'budget_exhausted'
  list(pip=as.numeric(x$PIPs),sets=x[['Credible set']][[2L]],removed=removed,
       outliers=x$Outliers,status=status,outer_iterations=length(lines),
       outer_difference=delta,outer_threshold=threshold)
}

carma_downstream <- function(carma,tab,R,N,panel,cfg) {
  keep <- setdiff(seq_len(nrow(R)),carma$removed)
  if(length(keep)<2L) stop('Fewer than two variants remain after CARMA filtering')
  x <- fit_model('RSS',tab$v[keep],R[keep,keep,drop=FALSE],N,panel,cfg)
  pip <- numeric(nrow(R));pip[keep] <- x$pip
  list(pip=pip,sets=unname(lapply(x$sets$cs %||% list(),function(s) keep[s])),
       removed=carma$removed,keep=keep,fit=compact_fit(x,length(keep)),
       status=if(isTRUE(x$converged)) 'converged' else 'nonconverged',niter=x$niter)
}

run_carma_method <- function(method,job,tab,R,cfg,job_path) {
  d <- file.path(job$output,method);dir.create(d,recursive=TRUE,showWarnings=FALSE)
  settings <- read_json('config.json')$carma
  # Restore/load the completed CARMA stage outside the downstream fitting timer.
  parent <- NULL
  if(method=='CARMA_SuSiE') {
    parent <- readRDS(file.path(job$output,'CARMA','result.rds'))
  }
  warnings <- character();set.seed(job$seeds[[method]])
  started <- proc.time()[3]
  ans <- tryCatch(withCallingHandlers({
    if(method=='CARMA') {
      x <- carma_native(tab$Z,R,settings,file.path(d,'native.log'))
    } else {
      if(is.null(parent$fit)) stop('CARMA failed; downstream fit unavailable')
      x <- carma_downstream(parent$fit,tab,R,job$N,job$identifiers$panel,cfg)
    }
    stopifnot(length(x$pip)==job$p,all(is.finite(x$pip)),all(x$pip>=0 & x$pip<=1))
    x$sets <- lapply(x$sets %||% list(),as.integer)
    stopifnot(all(vapply(x$sets,function(s) length(s)>0L && !anyDuplicated(s) && all(s>=1 & s<=job$p),logical(1))))
    x
  },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
  elapsed <- unname(proc.time()[3]-started);fail <- inherits(ans,'error')
  status <- if(fail) 'error' else ans$status
  removed <- if(fail) integer() else ans$removed
  carma_seconds <- if(method=='CARMA') elapsed else parent$summary$elapsed_seconds
  row <- c(job$identifiers,list(method=method,status=status,reported_convergence=status,
    N=job$N,N_ref=job$N_ref,p=job$p,p_study=job$p_study,
    n_cs=if(fail) NA_integer_ else length(ans$sets),
    elapsed_seconds=if(method=='CARMA') elapsed else elapsed+carma_seconds,
    additional_seconds=elapsed,carma_seconds=carma_seconds,
    timing_scope=if(method=='CARMA') 'native_CARMA_search_and_CS_construction' else 'CARMA_plus_downstream_RSS; shared_CARMA_not_rerun',
    carma_tau=settings$tau,carma_pve_upper_bound=read_json('config.json')$carma_prior_calibration$pve_upper_bound,
    carma_seed=if(method=='CARMA') job$seeds[[method]] else parent$summary$carma_seed,
    carma_status=if(method=='CARMA') status else parent$summary$status,
    removed_count=if(fail) NA_integer_ else length(removed),
    removed_causal=if(fail) NA_integer_ else sum(tab$causal[removed]==1),
    niter=if(fail) NA_integer_ else if(method=='CARMA') ans$outer_iterations else ans$niter,
    outer_difference=if(fail||method!='CARMA') NA_real_ else ans$outer_difference,
    outer_threshold=settings$epsilon.threshold*job$p,
    convergence_basis=if(method=='CARMA') 'native_outer_model_score_difference' else 'RSS_absolute_ELBO; upstream_CARMA_status_recorded_separately',
    convergence_tol=if(method=='CARMA') settings$epsilon.threshold else cfg$rss_tol,
    max_iter=if(method=='CARMA') settings$all.iter else cfg$rss_max_iter,
    reached_iteration_cap=if(fail) NA else if(method=='CARMA') status=='budget_exhausted' else ans$niter>=cfg$rss_max_iter,
    fallback_single_effect=FALSE,rss_ridge=if(method=='CARMA_SuSiE') 0 else NA_real_,
    warnings=paste(unique(warnings),collapse=' | '),error=if(fail) conditionMessage(ans) else ''))
  write_json(row,file.path(d,'summary.json'));files <- c('summary.json','result.rds')
  saveRDS(list(summary=row,study_variant_indices=tab$study_variant_index,fit=if(fail) NULL else ans),
          file.path(d,'result.rds'),compress='gzip')
  if(file.exists(file.path(d,'native.log'))) files <- c(files,'native.log')
  if(!fail) {
    write.table(data.frame(variant_index=seq_len(job$p)-1L,study_variant_index=tab$study_variant_index,pip=ans$pip),
      file.path(d,'pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
    write_json(list(indexing='zero-based panel and full-study indices',
      sets=unname(lapply(ans$sets,function(s) as.list(s-1L))),
      study_sets=unname(lapply(ans$sets,function(s) as.list(as.integer(tab$study_variant_index[s]))))),file.path(d,'credible_sets.json'))
    write_json(list(panel_indices=as.list(removed-1L),
      study_indices=as.list(as.integer(tab$study_variant_index[removed]))),file.path(d,'outliers.json'))
    files <- c(files,'pip.tsv','credible_sets.json','outliers.json')
  }
  commit(d,files,status)
  args <- c('storage.py','checkpoint','--job',job_path,'--method',method)
  if(system2(job$python,vapply(args,shQuote,character(1)))!=0L) stop('Could not publish CARMA checkpoint')
  cat('Saved',method,status,'seconds',row$elapsed_seconds,'\n');flush.console()
  invisible(NULL)
}
