# Fit each method to the same residual-variance-one marginal associations.
`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
read_json <- function(p) jsonlite::fromJSON(p,simplifyVector=FALSE)
sha <- function(p) digest::digest(file=p,algo='sha256',serialize=FALSE)
write_json <- function(x,p) {
  tmp <- paste0(p,'.',Sys.getpid(),'.partial')
  writeLines(jsonlite::toJSON(x,auto_unbox=TRUE,null='null',na='null',digits=NA,pretty=TRUE),tmp)
  if(!file.rename(tmp,p)) stop('Atomic JSON write failed')
}
commit <- function(d,files,status) write_json(list(files=setNames(lapply(files,function(x) sha(file.path(d,x))),files),status=status),file.path(d,'complete.json'))
load_ld <- function(path,p) {
  con <- file(path,'rb');on.exit(close(con));x <- readBin(con,'double',n=as.double(p)*p,size=8,endian='little')
  if(length(x)!=as.double(p)*p) stop('Wrong LD dimensions')
  R <- matrix(x,p,p,byrow=TRUE)
  stopifnot(all(is.finite(R)),max(abs(R-t(R)))<1e-8,max(abs(diag(R)-1))<1e-8);R
}
fit_model <- function(method,v,R,N,panel,cfg) {
  L <- min(as.integer(cfg$L_max),ncol(R)-1L)
  if(method %in% c('IW','IW100')) {
    args <- list(v=v,R0=R,N=N,L=L,track_fit=TRUE,
      eta0_init=as.numeric(unlist(cfg$eta0_initializations)),
      max_iter=cfg$iw_max_iter,tol=cfg$iw_tol,
      coverage=cfg$coverage,min_abs_corr=cfg$min_abs_corr,
      scaled_prior_variance=cfg$scaled_prior_variance,
      lambda_min=cfg$lambda_min,lambda_max=cfg$lambda_max,
      eta0_bounds=as.numeric(unlist(cfg$eta0_bounds)),
      ser_fallback=cfg$ser_fallback,partition_ser=cfg$partition_ser,
      optimizer_starts=cfg$iw_optimizer_starts,estimate_prior_variance=TRUE,
      purity_matrix='R0')
    if(method=='IW100') args$eta0_init <- cfg$iw100_eta0_init
    # Explicit v9 limit: 200 iterations for every initialization.
    return(do.call(susieRobust::susie_iw,args))
  }
  stopifnot(method %in% c('RSS','RSS_weak','RSS_shrinkage'))
  lambda_started <- proc.time()[3]
  ridge <- switch(method, RSS=0, RSS_weak=cfg$rss_fixed_lambda,
    RSS_shrinkage=suppressMessages(susieR::estimate_s_rss(
      z=sqrt(N)*v,R=R,method='null-mle')))
  # z is already on the Gaussian score scale. Supplying n to this helper
  # would apply a second, inappropriate Wald/PVE adjustment.
  stopifnot(length(ridge)==1L,is.finite(ridge),ridge>=0,ridge<=1)
  lambda_seconds <- unname(proc.time()[3]-lambda_started)
  Rfit <- if(method=='RSS') R else (1-ridge)*R+ridge*diag(nrow(R))
  # Working Gaussian sufficient statistics; yty is an additive likelihood constant
  # when residual variance is fixed. It is not an observed phenotype variance.
  x <- susieR::susie_ss(XtX=N*Rfit,Xty=N*v,yty=N,n=N,L=L,
    residual_variance=1,estimate_residual_variance=FALSE,standardize=FALSE,
    estimate_prior_variance=TRUE,estimate_prior_method='optim',scaled_prior_variance=cfg$scaled_prior_variance,
    max_iter=cfg$rss_max_iter,tol=cfg$rss_tol,convergence_method='elbo',
    coverage=NULL,check_prior=FALSE,refine=FALSE)
  x$pip <- susieR::susie_get_pip(x)
  x$sets <- susieR::susie_get_cs(x,Xcorr=R,coverage=cfg$coverage,
    min_abs_corr=cfg$min_abs_corr,n_purity=ncol(R))
  x$L <- L;x$rss_ridge <- ridge;x$selected_lambda <- ridge
  x$lambda_hat <- if(method=='RSS_shrinkage') ridge else NA_real_
  x$lambda_estimation_seconds <- if(method=='RSS_shrinkage') lambda_seconds else 0
  x
}
compact_fit <- function(x,p) {
  if(is.language(x)||is.function(x)||is.environment(x)) return(NULL)
  if(is.matrix(x)&&identical(dim(x),c(as.integer(p),as.integer(p)))) return(NULL)
  if(!is.list(x)) return(x)
  a <- attributes(x);y <- lapply(x,compact_fit,p=p);attributes(y) <- a;y
}
main <- function() {
  .libPaths(c(Sys.getenv('RCC_R_LIBRARY',unset=file.path(getwd(),'r-library')),.libPaths()))
  source('r_environment.R');check_r_environment()
  job_path <- commandArgs(trailingOnly=TRUE)[1];job <- read_json(job_path)
  cfg <- read_json('config.json')$fitting
  tab <- read.delim(job$truth,check.names=FALSE);R <- load_ld(job$ld,job$p)
  stopifnot(identical(as.integer(tab$variant_index),seq_len(job$p)-1L),all(is.finite(tab$v)),
    max(abs(tab$Z-sqrt(job$N)*tab$v))<1e-9,
    length(tab$study_variant_index)==job$p,!anyDuplicated(tab$study_variant_index))
  source('carma.R')
  for(method in unlist(job$methods_to_run)) {
    if(method %in% c('CARMA','CARMA_SuSiE')) {
      run_carma_method(method,job,tab,R,cfg,job_path);gc(verbose=FALSE);next
    }
    d <- file.path(job$output,method);dir.create(d,recursive=TRUE,showWarnings=FALSE)
    set.seed(job$seeds[[method]]);warnings <- character();started <- proc.time()[3]
    cat('Fitting',method,'\n');flush.console()
    ans <- tryCatch(withCallingHandlers({
      x <- fit_model(method,tab$v,R,job$N,job$identifiers$panel,cfg)
      stopifnot(length(x$pip)==job$p,all(is.finite(x$pip)),all(x$pip>=0 & x$pip<=1));x
    },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
    elapsed <- unname(proc.time()[3]-started);fail <- inherits(ans,'error');is_iw <- method %in% c('IW','IW100')
    status <- if(fail) 'error' else if(isTRUE(ans$converged)) 'converged' else 'nonconverged'
    fit <- if(fail) NULL else compact_fit(ans,job$p)
    multi <- fit$diagnostics$multistart;history <- multi$history
    iterations <- if(is_iw) fit$diagnostics$posterior$iterations %||% NA_integer_ else fit$niter %||% NA_integer_
    elbo <- if(is_iw) fit$raw_fit$elbo %||% numeric() else fit$elbo %||% numeric()
    max_iter <- if(is_iw) cfg$iw_max_iter else cfg$rss_max_iter
    row <- c(job$identifiers,list(method=method,status=status,reported_convergence=status,N=job$N,N_ref=job$N_ref,p=job$p,p_study=job$p_study,
      eta0=fit$eta0 %||% NA_real_,lambda=fit$selected_lambda %||% NA_real_,model_L=fit$L %||% NA_integer_,
      n_cs=if(fail) NA_integer_ else length(fit$sets$cs %||% list()),elapsed_seconds=elapsed,
      timing_scope='lambda_estimation_plus_model_fitting_and_CS_construction; excludes input_loading_output_writing',
      lambda_hat=fit$lambda_hat %||% NA_real_,lambda_used=fit$selected_lambda %||% NA_real_,
      lambda_estimation_seconds=if(fail) NA_real_ else fit$lambda_estimation_seconds %||% 0,
      convergence_basis=if(is_iw) 'IW_core_relative_ELBO_and_parameter_stationarity_plus_fallback' else 'RSS_absolute_ELBO',
      convergence_tol=if(is_iw) cfg$iw_tol else cfg$rss_tol,max_iter=max_iter,
      selected_parameter_converged=if(fail||!is_iw) NA else isTRUE(fit$diagnostics$optimizer$converged),
      fallback_single_effect=if(fail) FALSE else isTRUE(fit$postprocess$fallback_used),
      raw_n_cs=if(fail||!is_iw) NA_integer_ else length(fit$raw_sets %||% list()),
      niter=iterations,reached_iteration_cap=if(is.na(iterations)) NA else iterations>=max_iter,
      last_elbo_change=if(length(elbo)>1) tail(diff(elbo),1) else NA_real_,
      iw_relative_elbo_change=fit$diagnostics$posterior$relative_change %||% NA_real_,
      elbo_initial=head(elbo,1) %||% NA_real_,elbo_final=tail(elbo,1) %||% NA_real_,
      n_initializations=multi$n_initializations %||% NA_integer_,
      n_converged_initializations=multi$n_converged %||% NA_integer_,
      selected_initialization=multi$selected_initial_eta0 %||% NA_real_,total_iw_iterations=multi$total_iterations %||% NA_integer_,
      spectrum_elapsed_seconds=multi$spectrum_elapsed_seconds %||% NA_real_,
      selection_pool=multi$selection_pool %||% NA_character_,
      rss_ridge=if(is_iw) NA_real_ else fit$rss_ridge %||% NA_real_,
      warnings=paste(unique(warnings),collapse=' | '),error=if(fail) conditionMessage(ans) else ''))
    write_json(row,file.path(d,'summary.json'));files <- c('result.rds','summary.json')
    if(!fail && is_iw) {
      write.table(history,file.path(d,'initialization_history.tsv'),sep='\t',quote=TRUE,row.names=FALSE)
      traces <- do.call(rbind,lapply(seq_along(multi$traces),function(i) {
        tr <- multi$traces[[i]];if(is.null(tr)||!nrow(tr)) return(NULL)
        cbind(initialization=i,initial_eta0=history$initial_eta0[i],tr)
      }))
      if(is.null(traces)) traces <- data.frame(initialization=integer(),initial_eta0=numeric(),iteration=integer(),elbo=numeric())
      write.table(traces,file.path(d,'initialization_elbo.tsv'),sep='\t',quote=TRUE,row.names=FALSE)
      files <- c(files,'initialization_history.tsv','initialization_elbo.tsv')
    }
    if(!fail) {
      write.table(data.frame(variant_index=seq_len(job$p)-1L,study_variant_index=tab$study_variant_index,pip=fit$pip),file.path(d,'pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
      write_json(list(indexing='sets are zero-based panel indices; study_sets use full-study indices',
        sets=unname(lapply(fit$sets$cs %||% list(),function(x) as.list(as.integer(x)-1L))),
        study_sets=unname(lapply(fit$sets$cs %||% list(),function(x) as.list(as.integer(tab$study_variant_index[x]))))),file.path(d,'credible_sets.json'))
      files <- c(files,'pip.tsv','credible_sets.json')
    }
    saveRDS(list(summary=row,study_variant_indices=tab$study_variant_index,fit=fit),file.path(d,'result.rds'),compress='gzip')
    commit(d,files,status);cat('Saved',method,status,'seconds',elapsed,'\n');flush.console()
    args <- c('storage.py','checkpoint','--job',job_path,'--method',method)
    if(system2(job$python,vapply(args,shQuote,character(1)))!=0L) stop('Could not publish durable checkpoint')
    rm(ans,fit);gc(verbose=FALSE)
  }
}
if(sys.nframe()==0L) main()
