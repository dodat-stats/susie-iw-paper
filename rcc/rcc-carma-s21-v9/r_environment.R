r_environment <- function() {
  p <- jsonlite::fromJSON('packages/provenance.json',simplifyVector=FALSE)
  stopifnot(as.character(packageVersion('susieR'))=='0.16.6',as.character(packageVersion('susieRobust'))=='0.0.0.9015')
  d <- formals(susieRobust::susie_iw)
  stopifnot(all(c('eta0_init','max_iter','tol','track_fit') %in% names(d)))
  # Actual arguments come from the frozen config, not package defaults.
  cfg <- jsonlite::fromJSON('config.json')$fitting
  stopifnot(cfg$iw_max_iter==200,cfg$rss_max_iter==100,
    cfg$iw_tol==1e-4,cfg$rss_tol==1e-4)
  pkgs <- c('susieR','susieRobust','jsonlite','digest','matrixStats','mixsqp','Rfast','cpp11','cpp11armadillo','CARMA','Rcpp','RcppArmadillo','RcppGSL','glmnet')
  stopifnot(as.character(packageVersion('CARMA'))=='1.0')
  temp <- tempfile('carma-source-');dir.create(temp);on.exit(unlink(temp,recursive=TRUE))
  utils::untar('packages/CARMA_1.0_856f0fb.tar.gz',files='CARMA/R/CARMA.R',exdir=temp)
  e <- new.env();sys.source(file.path(temp,'CARMA/R/CARMA.R'),envir=e)
  stopifnot(identical(deparse(body(e$CARMA)),deparse(body(CARMA::CARMA))))
  functions <- c('susie_ss','susie_rss','estimate_s_rss','sufficient_stats_constructor','summary_stats_constructor','susie_workhorse')
  list(R=as.character(getRversion()),packages=setNames(lapply(pkgs,function(x) as.character(packageVersion(x))),pkgs),
    carma_function=digest::digest(body(CARMA::CARMA),algo='sha256'),
    carma_commit=p$CARMA$commit_prefix,
    susieR_commit=p$susieR$commit,susieRobust_commit=p$susieRobust_commit,
    configured_fitting=jsonlite::fromJSON(jsonlite::toJSON(
      jsonlite::fromJSON('config.json',simplifyVector=FALSE)$fitting,
      auto_unbox=TRUE,digits=NA),simplifyVector=FALSE),
    upstream_functions=setNames(lapply(functions,function(x) digest::digest(body(get(x,asNamespace('susieR'))),algo='sha256')),functions),
    iw_functions=setNames(lapply(c('susie_iw','iw_fit_multistart','iw_fit'),function(x) digest::digest(body(get(x,asNamespace('susieRobust'))),algo='sha256')),c('susie_iw','iw_fit_multistart','iw_fit')))
}
check_r_environment <- function() {
  if(!identical(jsonlite::fromJSON('.environment/r.json',simplifyVector=FALSE),r_environment())) stop('R environment changed; restore the recorded environment')
}
