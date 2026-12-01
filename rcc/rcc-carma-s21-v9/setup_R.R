# Probe in a fresh R process: install.packages() may upgrade a dependency that
# the installer already has loaded. Checking that same session can then fail
# even though installation and its separate-process loading tests succeeded.
dependency_probe <- function(package, library_paths = .libPaths()) {
 script <- tempfile('dependency-probe-',fileext='.R')
 on.exit(unlink(script),add=TRUE)
 writeLines(c(paste0('.libPaths(',paste(deparse(library_paths),collapse=''),')'),
   paste0('tryCatch({loadNamespace(',deparse(package),'); cat("Dependency loads successfully\\n"); quit(status=0L)}, ',
     'error=function(e) {cat(conditionMessage(e), "\\n", file=stderr()); quit(status=1L)})')),script)
 output <- suppressWarnings(system2(file.path(R.home('bin'),'Rscript'),
   c('--vanilla',shQuote(script)),stdout=TRUE,stderr=TRUE))
 status <- attr(output,'status')
 list(ok=is.null(status)||identical(status,0L),output=output)
}

lib <- Sys.getenv('RCC_R_LIBRARY',unset=file.path(getwd(),'r-library'))
dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=600)
if('--record-only' %in% commandArgs(TRUE)) {
 source('r_environment.R');x <- r_environment();dir.create('.environment',showWarnings=FALSE)
 p <- '.environment/r.json'
 if(file.exists(p)&&!identical(jsonlite::fromJSON(p,simplifyVector=FALSE),x)) stop('Environment changed')
 writeLines(jsonlite::toJSON(x,auto_unbox=TRUE,pretty=TRUE),p)
} else {
 if(file.exists('.environment/r.json')) {
  source('r_environment.R');check_r_environment();cat('Existing R environment verified.\n');quit(status=0)
 }
 if(!nzchar(Sys.which('gsl-config'))) stop('Load the RCC gsl module before installing')
 # Scope compiler compatibility flags to this installation, never edit ~/.R/Makevars.
 flags <- tempfile(fileext='.Makevars')
 gcc <- if(Sys.info()[['sysname']]=='Linux') tryCatch(system2('g++','-dumpversion',stdout=TRUE),error=function(e) '') else ''
 major <- suppressWarnings(as.integer(strsplit(gcc[1],'.',fixed=TRUE)[[1]][1]))
 link <- if(!is.na(major)&&major<9) 'PKG_LIBS += -lstdc++fs' else character()
 writeLines(link,flags);Sys.setenv(R_MAKEVARS_USER=flags)
 for(p in c('jsonlite','digest','matrixStats','reshape','mixsqp','crayon','ggplot2','BH','RcppEigen','Rfast','cpp11','cpp11armadillo','dplyr','glmnet','Rcpp','RcppArmadillo','RcppGSL')) {
  probe <- dependency_probe(p)
  if(!probe$ok) {
   cat('Installing dependency: ',p,'\n',paste(probe$output,collapse='\n'),'\n',sep='')
   install.packages(p,lib=lib,Ncpus=1L)
   probe <- dependency_probe(p)
  }
  if(!probe$ok) stop('Dependency failed to load in a fresh R process: ',p,'\n',paste(probe$output,collapse='\n'))
  cat('Verified dependency in a fresh R process: ',p,'\n',sep='')
 }
 prov <- jsonlite::fromJSON('packages/provenance.json',simplifyVector=FALSE)
 for(n in names(prov$archives)) stopifnot(digest::digest(file=file.path('packages',n),algo='sha256',serialize=FALSE)==prov$archives[[n]])
 for(archive in c('susieR_0.16.6.tar.gz','susieRobust_0.0.0.9015.tar.gz','CARMA_1.0_856f0fb.tar.gz')) {
  writeLines(c(link,if(startsWith(archive,'susieR_')) 'PKG_CPPFLAGS += -include math.h'),flags)
  status <- system2(file.path(R.home('bin'),'R'),c('CMD','INSTALL','--preclean',shQuote(paste0('--library=',lib)),shQuote(file.path('packages',archive))))
  if(status!=0L) stop('Installation failed: ',archive)
 }
 unlink(flags)
}
