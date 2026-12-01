source('packages/qc/dentist-locus/dentist-locus.R')

fit_qc_rss <- function(method, tab, R, job, cfg, qc_cfg, output) {
  attempt <- tempfile('qc_', tmpdir=output);dir.create(attempt)
  on.exit({
    # Keep failure diagnostics as well as successful QC logs, without dense inputs.
    for(log in list.files(attempt,pattern='\\.log$',full.names=TRUE))
      file.copy(log,file.path(output,basename(log)),overwrite=TRUE)
    unlink(attempt,recursive=TRUE)
  },add=TRUE)
  started <- proc.time()[3]
  locus <- NULL
  if(method=='DENTIST + RSS') {
    qc <- dentist_locus(z=sqrt(job$N)*tab$v,R0=R,N_ref=job$N_ref,
      n_iter=qc_cfg$dentist_iterations,svd_prop=qc_cfg$dentist_svd_prop,
      p_threshold=qc_cfg$dentist_p_threshold,threads=1L,
      timeout=qc_cfg$dentist_timeout_seconds,
      output_prefix=file.path(attempt,'dentist'))
    keep <- qc$keep
    write.table(qc$statistics,file.path(output,'qc_statistics.tsv'),
      sep='\t',quote=FALSE,row.names=FALSE)
    file.copy(qc$diagnostics$log,file.path(output,'dentist.log'))
    write_json(qc$settings,file.path(output,'qc_settings.json'))
  } else {
    stopifnot(method=='DENTIST-S + RSS')
    vfile <- file.path(attempt,'v.bin')
    writeBin(as.double(tab$v),vfile,size=8L,endian='little')
    statistics <- file.path(output,'qc_statistics.tsv')
    args <- c('qc_slalom.py',vfile,job$ld,job$p,job$N,statistics)
    code <- system2(job$python,vapply(as.character(args),shQuote,character(1)),
      stdout=file.path(output,'slalom.log'),stderr=file.path(output,'slalom.log'),
      timeout=qc_cfg$slalom_timeout_seconds)
    if(code!=0L) stop('DENTIST-S adapter failed; inspect slalom.log')
    statistics <- read.delim(statistics)
    stopifnot(identical(statistics$index,seq_len(job$p)),all(statistics$removed %in% 0:1))
    keep <- which(statistics$removed==0L)
    locus <- read_json(file.path(output,'qc_statistics.locus.json'))
    write_json(qc_cfg,file.path(output,'qc_settings.json'))
  }
  stopifnot(!anyDuplicated(keep),all(keep %in% seq_len(job$p)))
  qc_seconds <- unname(proc.time()[3]-started)
  selection <- data.frame(variant_index=seq_len(job$p)-1L,
    study_variant_index=tab$study_variant_index,causal=tab$causal,
    retained=seq_len(job$p) %in% keep)
  write.table(selection,file.path(output,'qc_selection.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  rss_start <- proc.time()[3]
  if(length(keep)) {
    rr <- R[keep,keep,drop=FALSE]
    if(length(keep)==1L) {
      # The v9 p-1 cap is undefined for a singleton; fit its single effect explicitly.
      fit <- susieR::susie_ss(XtX=job$N*rr,Xty=job$N*tab$v[keep],yty=job$N,n=job$N,L=1,
        residual_variance=1,estimate_residual_variance=FALSE,standardize=FALSE,
        estimate_prior_variance=TRUE,estimate_prior_method='optim',scaled_prior_variance=cfg$scaled_prior_variance,
        max_iter=cfg$rss_max_iter,tol=cfg$rss_tol,convergence_method='elbo',
        coverage=NULL,check_prior=FALSE,refine=FALSE)
      fit$pip <- susieR::susie_get_pip(fit)
      fit$sets <- susieR::susie_get_cs(fit,Xcorr=rr,coverage=cfg$coverage,min_abs_corr=cfg$min_abs_corr,n_purity=1)
      fit$L <- 1L
    } else fit <- fit_model('RSS',tab$v[keep],rr,job$N,job$identifiers$panel,cfg)
    fit$sets$cs <- lapply(fit$sets$cs,function(cs) keep[cs])
    pip <- numeric(job$p);pip[keep] <- fit$pip;fit$pip <- pip
  } else {
    fit <- list(pip=numeric(job$p),sets=list(cs=list()),L=0L,
      converged=NA,niter=0L,elbo=numeric(),qc_no_variants=TRUE)
  }
  rss_seconds <- if(length(keep)) unname(proc.time()[3]-rss_start) else 0
  fit$qc_keep <- keep;fit$qc_n_retained <- length(keep)
  fit$qc_n_removed <- job$p-length(keep)
  fit$qc_causal_removed <- sum(selection$causal==1 & !selection$retained)
  fit$qc_elapsed_seconds <- qc_seconds;fit$rss_elapsed_seconds <- rss_seconds
  fit$rss_fitted <- length(keep)>0L;fit$slalom <- locus
  fit
}
