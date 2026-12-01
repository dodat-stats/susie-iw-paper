Sys.setenv(OMP_NUM_THREADS=4,OPENBLAS_NUM_THREADS=4,MKL_NUM_THREADS=4,VECLIB_MAXIMUM_THREADS=4)
source('analysis_config.R');source('fit_models.R')
publish <- function(locus,rep,n,method) {
  args<-c(shQuote('replicate_worker.py'),'publish-fit','--locus',shQuote(locus),'--rep',rep,'--n',n,'--method',method)
  if(system2(python,args)!=0L) stop('Fit saved locally; cloud commit failed. Resume to retry the upload.')
}
save_artifacts <- function(record,variants,out) {
  path<-file.path(out,'fit.rds');saveRDS(record,paste0(path,'.partial'))
  if(!file.rename(paste0(path,'.partial'),path)) stop('Cannot commit fit')
  write_tab(data.frame(variant_id=variants$variant_id,eligible=record$eligible,PIP=record$pip),file.path(out,'pip.tsv.gz'),TRUE)
  write_tab(cs_table(record$fit,variants,record$retained_indices),file.path(out,'cs_members.tsv'))
  jsonlite::write_json(record$summary,file.path(out,'summary.json.partial'),auto_unbox=TRUE,na='null',pretty=TRUE)
  if(!file.rename(file.path(out,'summary.json.partial'),file.path(out,'summary.json'))) stop('Cannot commit summary')
}
main <- function(args=commandArgs(trailingOnly=TRUE)) {
  if(length(args)!=4L) stop('Usage: Rscript fit_one.R LOCUS REP N_REFERENCE RSS|IW')
  locus<-args[1];rep<-as.integer(args[2]);n<-as.integer(args[3]);method<-args[4]
  stopifnot(locus %in% available_loci,method %in% methods,n %in% reference_sizes,rep>=1)
  key<-sprintf('%s/rep%03d/n%d',locus,rep,n);base<-file.path('results',key)
  panel<-read_json(file.path(base,'panel.json'));meta<-read_json(file.path('inputs',locus,'meta.json'))
  stopifnot(panel$locus==locus,panel$replication==rep,panel$n_reference==n)
  keep<-as.integer(unlist(panel$retained_indices_1based));p<-length(keep)
  vfile<-file.path('inputs',locus,'variants.tsv');afile<-file.path('inputs',locus,'associations.tsv')
  stopifnot(sha(vfile)==meta$variants_sha256,sha(afile)==meta$associations_sha256)
  variants<-read.delim(vfile,check.names=FALSE);a<-read.delim(afile,check.names=FALSE)
  stopifnot(identical(variants$variant_id,a$variant_id),nrow(variants)==panel$p_full,
            all(a$n==panel$n_gwas),length(unique(keep))==p,all(keep>=1 & keep<=nrow(a)))
  out<-file.path(base,method);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  path<-file.path(out,'fit.rds');fingerprint<-code_fingerprint()
  if(file.exists(path)) {
    old<-readRDS(path)
    if(old$fit_signature!=panel$fit_signature || old$code_fingerprint!=fingerprint) stop('Saved fit identity/code differs')
    if(old$status %in% c('converged','nonconverged')) {
      save_artifacts(old,variants,out)
      publish(locus,rep,n,method);cat('Reused',key,method,old$status,'\n');return(invisible(old))
    }
  }
  warnings<-character();start<-proc.time()[3]
  set.seed(20261106L) # Hold any algorithmic randomness fixed across LD replications.
  answer<-tryCatch(withCallingHandlers({
    if(p<11) stop('Too few SNPs pass reference QC; no redraw or automatic QC relaxation')
    R<-read_ld(file.path('work',key,'ld.bin'),p,panel$ld_sha256)
    fit_method(method,a$v[keep],R,panel$n_gwas)
  },warning=function(w) {warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=identity)
  failed<-inherits(answer,'error')
  if(!failed && (length(answer$pip)!=p || any(!is.finite(answer$pip)) || any(answer$pip<0 | answer$pip>1))) {
    answer<-simpleError('Invalid PIP vector returned');failed<-TRUE
  }
  status<-if(failed) 'error' else if(isTRUE(answer$converged)) 'converged' else 'nonconverged'
  fit<-if(failed) NULL else compact(answer,p)
  pip<-rep(NA_real_,nrow(variants));if(!failed) pip[keep]<-fit$pip
  eligible<-seq_len(nrow(variants)) %in% keep
  summary<-list(locus=locus,replication=rep,n_reference=n,method=method,status=status,
    n_gwas=panel$n_gwas,p_full=panel$p_full,p_retained=p,n_cs=if(failed) NA_integer_ else length(fit$sets[['cs']]),
    eta0=fit$eta0 %||% NA_real_,lambda=fit$selected_lambda %||% NA_real_,
    selected_L=fit$selected_L %||% NA_integer_,L_max_requested=fit_settings$L_max,algorithm_seed=20261106L,
    tol=fit_settings$tol,convergence_criterion=if(method=='RSS') 'absolute_elbo' else 'relative_elbo',
    elapsed_seconds=unname(proc.time()[3]-start),ld_seconds=panel$ld_seconds,
    sample_sha256=panel$identity$sample_sha256,ld_sha256=panel$ld_sha256,
    fit_signature=panel$fit_signature,error=if(failed) conditionMessage(answer) else '',warnings=paste(unique(warnings),collapse=' | '))
  summary<-c(summary,iteration_summary(fit,method))
  record<-c(summary,list(summary=summary,code_fingerprint=fingerprint,fit_settings=fit_settings,
    package_versions=lapply(c('susieR','susieRobust'),packageVersion),session_info=capture.output(sessionInfo()),
    variant_ids=variants$variant_id,retained_indices=keep,pip=pip,eligible=eligible,fit=fit))
  # Release every dense LD/covariance object before the small cloud-transfer process.
  rm(answer,fit);if(exists('R',inherits=FALSE)) rm(R);invisible(gc())
  save_artifacts(record,variants,out)
  publish(locus,rep,n,method)
  print(as.data.frame(summary,stringsAsFactors=FALSE))
  if(failed) stop(summary$error)
  invisible(record)
}
if(sys.nframe()==0L) main()
