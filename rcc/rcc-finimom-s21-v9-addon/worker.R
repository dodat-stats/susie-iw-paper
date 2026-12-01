args <- commandArgs(TRUE)
job <- jsonlite::read_json(args[[1]], simplifyVector=TRUE)
root <- job$addon_root
source(file.path(root, 'fit_finimom.R'))
cfg <- jsonlite::read_json(file.path(root, 'config.json'), simplifyVector=TRUE)
expected <- jsonlite::read_json(file.path(root,'.environment/r.json'), simplifyVector=TRUE)
for (pkg in names(expected$packages))
  stopifnot(as.character(packageVersion(pkg)) == expected$packages[[pkg]])
stopifnot(as.character(getRversion()) == expected$R,
          as.character(packageVersion('finimom')) == cfg$finimom_version)
tr <- read.delim(job$truth, check.names=FALSE)
con <- file(job$ld,'rb'); vals <- readBin(con,'double',n=job$p*job$p,size=8,endian='little'); close(con)
stopifnot(length(vals)==job$p*job$p, nrow(tr)==job$p)
R <- matrix(vals,job$p,job$p,byrow=TRUE)
stopifnot(all(is.finite(tr$v)), all(is.finite(R)), max(abs(R-t(R)))<1e-8,
          max(abs(diag(R)-1))<1e-8)
warnings <- character()
started <- proc.time()[['elapsed']]
error <- NULL
fit <- tryCatch(withCallingHandlers(
  fit_finimom(tr$v, R, job$N, job$identifiers$panel=='in_sample',job$seed,cfg$finimom),
  warning=function(w) { warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning') }),
  error=function(e) {error <<- conditionMessage(e); NULL})
elapsed <- proc.time()[['elapsed']]-started
summary <- c(job$identifiers, list(method='FiniMOM', N=job$N,p=job$p,p_study=job$p_study,
  status=if (is.null(error)) 'completed_unassessed' else 'error',
  elapsed_seconds=elapsed, seed=job$seed, error=error, warnings=as.list(warnings),
  niter=cfg$finimom$niter,burnin=cfg$finimom$burnin,
  tau=finimom::estimate_tau(job$N),u=if(job$identifiers$panel=='in_sample') 2 else 2.25,
  check_ld=if(job$identifiers$panel=='in_sample') cfg$finimom$check_ld_in_sample else cfg$finimom$check_ld_reference,
  timing_scope='native call including tau calibration, LD clumping/check, MCMC, PIPs and native CS; excludes input I/O and post-fit diagnostics',
  reported_convergence=NULL,convergence_basis='fixed MCMC budget; no convergence certificate'))
if (!is.null(fit)) {
  saveRDS(fit,file.path(job$output,'result.rds'),compress=TRUE)
  checked <- tryCatch(summarize_native(fit,job$p),error=function(e) {
    summary$status <<- 'error'; summary$error <<- paste('Output validation:',conditionMessage(e)); NULL
  })
  if (!is.null(checked)) {
    jsonlite::write_json(checked,file.path(job$output,'native.json'),auto_unbox=TRUE,digits=NA,null='null')
    write.table(data.frame(variant_index=tr$variant_index,study_variant_index=tr$study_variant_index,pip=fit$pip),
                file.path(job$output,'pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  }
}
jsonlite::write_json(summary,file.path(job$output,'summary.json'),auto_unbox=TRUE,digits=NA,null='null')
