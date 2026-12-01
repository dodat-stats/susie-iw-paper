source('environment.R')
source('simulation_fit.R') # Exact fit_model/compact_fit functions copied from the v9 simulation.
job <- read_json(commandArgs(TRUE)[1]);panel <- job$panel;method <- job$method
cfg <- read_json('simulation_config.json')$fitting
tab <- read.delim(job$input,check.names=FALSE);p <- as.integer(panel$p_retained);N <- panel$n_gwas
stopifnot(nrow(tab)==p,all(is.finite(tab$v)),max(abs(tab$z-sqrt(N)*tab$v))<1e-9,
  identical(as.integer(tab$study_variant_index)+1L,as.integer(unlist(panel$retained_indices_1based))),
  sha(job$ld)==panel$ld_sha256)
R <- load_ld(job$ld,p);set.seed(job$seed)
warnings <- character();start <- proc.time()[3]
fit <- tryCatch(withCallingHandlers(fit_model(method,tab$v,R,N,if(panel$replication==0)'in_sample' else 'reference',cfg),
  warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
elapsed <- unname(proc.time()[3]-start);failed <- inherits(fit,'error')
if(!failed) stopifnot(length(fit$pip)==p,all(is.finite(fit$pip)),all(fit$pip>=0 & fit$pip<=1))
status <- if(failed)'error' else if(isTRUE(fit$converged))'converged' else 'nonconverged'
error <- if(failed)conditionMessage(fit) else ''
x <- if(failed)NULL else compact_fit(fit,p);rm(fit);gc(FALSE)
multi <- x$diagnostics$multistart
summary <- list(locus=panel$locus,replication=panel$replication,n_reference=panel$n_reference,
  panel=if(panel$replication==0)'in_sample' else 'reference',method=method,status=status,N=N,
  p_full=panel$p_full,p_retained=p,n_cs=if(failed)NA_integer_ else length(x$sets$cs %||% list()),
  eta0=x$eta0 %||% NA_real_,lambda=x$selected_lambda %||% NA_real_,
  niter=if(method=='IW')x$diagnostics$posterior$iterations %||% NA_integer_ else x$niter %||% NA_integer_,
  total_iterations=if(method=='IW')multi$total_iterations %||% NA_integer_ else x$niter %||% NA_integer_,
  selected_initial_eta0=multi$selected_initial_eta0 %||% NA_real_,
  n_converged_initializations=multi$n_converged %||% NA_integer_,
  fallback=isTRUE(x$postprocess$fallback_used),elapsed_seconds=elapsed,
  warnings=paste(unique(warnings),collapse=' | '),error=error,
  score_convention='sqrt(N)*v',signature=job$signature)
out <- job$output;files <- c('summary.json','fit.rds')
write_json(summary,file.path(out,'summary.json'))
saveRDS(list(summary=summary,variant_ids=tab$variant_id,study_variant_indices=tab$study_variant_index,fit=x),file.path(out,'fit.rds'),compress='gzip')
if(!failed) {
  pip <- data.frame(variant_id=tab$variant_id,study_variant_index=tab$study_variant_index,PIP=x$pip)
  con <- gzfile(file.path(out,'pip.tsv.gz'),'wt');write.table(pip,con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
  cs <- x$sets$cs %||% list()
  members <- do.call(rbind,lapply(seq_along(cs),function(k) {
    j <- cs[[k]];data.frame(CS=names(cs)[k],variant_id=tab$variant_id[j],study_variant_index=tab$study_variant_index[j],PIP=x$pip[j])
  }))
  if(is.null(members)) members <- data.frame(CS=character(),variant_id=character(),study_variant_index=integer(),PIP=numeric())
  write.table(members,file.path(out,'cs_members.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  files <- c(files,'pip.tsv.gz','cs_members.tsv')
  if(method=='IW'&&!is.null(multi$history)) {
    write.table(multi$history,file.path(out,'initialization_history.tsv'),sep='\t',quote=TRUE,row.names=FALSE)
    files <- c(files,'initialization_history.tsv')
  }
  if(method=='RSS'&&panel$replication==0) {
    # Every alpha entry of retained components, including SNPs outside their CSs.
    effects <- x$sets$cs_index %||% integer()
    alpha <- x$alpha[effects,,drop=FALSE]
    if(nrow(alpha))stopifnot(max(abs(rowSums(alpha)-1))<1e-6)
    con <- gzfile(file.path(out,'silver_alpha.tsv.gz'),'wt')
    write.table(data.frame(component=effects,alpha,check.names=FALSE),con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
    files <- c(files,'silver_alpha.tsv.gz')
  }
  if(panel$replication==0 && method=='RSS') {
    # Posterior expected genetic PVE; fitted on standardized phenotype scale.
    mu <- colSums(x$alpha*x$mu)
    a <- x$alpha*x$mu
    Eg <- as.numeric(crossprod(mu,R%*%mu)) + sum(x$alpha*x$mu2) - sum((a%*%R)*a)
    # IW fallback/structure may not expose these moments; RSS is the intended baseline.
    if(method=='RSS') {
      summary$regional_pve_posterior_mean <- Eg
      summary$regional_pve_posterior_effects <- as.numeric(crossprod(mu,R%*%mu))
      write_json(summary,file.path(out,'summary.json'))
    }
  }
}
write_json(list(fingerprint=job$fingerprint,signature=job$signature,method=method,status=status,
  files=setNames(lapply(files,function(f)sha(file.path(out,f))),files)),file.path(out,'complete.json'))
cat(method,status,'n_cs=',summary$n_cs,'iterations=',summary$niter,'seconds=',elapsed,'\n')
