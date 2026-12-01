lib <- Sys.getenv('RCC_R_LIBRARY',unset=file.path(getwd(),'r-library'))
dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=600)
if('--record-only' %in% commandArgs(trailingOnly=TRUE)) {
  source('r_environment.R');env <- r_environment();dir.create('.environment',showWarnings=FALSE)
  f <- '.environment/r.json'
  if(file.exists(f)&&!identical(jsonlite::fromJSON(f,simplifyVector=FALSE),env)) stop('R environment changed; do not replace a running experiment environment')
  writeLines(jsonlite::toJSON(env,auto_unbox=TRUE,pretty=TRUE),f)
  cat('Recorded susieR 0.16.6 and susieRobust 0.0.0.9015.\n')
} else {
  # User Makevars is scoped to this installer; no changes to ~/.R or system files.
  old <- Sys.getenv('R_MAKEVARS_USER',unset=NA_character_)
  candidates <- if(!is.na(old)) path.expand(old) else path.expand(c(paste0('~/.R/Makevars-',R.version$platform),'~/.R/Makevars'))
  candidates <- candidates[file.exists(candidates)]
  inherited <- if(length(candidates)) readLines(candidates[1],warn=FALSE) else character()
  flags <- tempfile('v6-compiler-',fileext='.Makevars')
  gcc <- if(Sys.info()[['sysname']]=='Linux') tryCatch(system2('g++','-dumpversion',stdout=TRUE),error=function(e) '') else ''
  gcc_major <- suppressWarnings(as.integer(strsplit(gcc[1],'.',fixed=TRUE)[[1]][1]))
  link <- if(!is.na(gcc_major)&&gcc_major<9) 'PKG_LIBS += -lstdc++fs' else character()
  writeLines(c(inherited,link),flags);Sys.setenv(R_MAKEVARS_USER=flags)
  for(p in c('jsonlite','digest','matrixStats','reshape','mixsqp','crayon','ggplot2','BH','RcppEigen','Rfast','cpp11','cpp11armadillo')) {
    if(!requireNamespace(p,quietly=TRUE)) install.packages(p,lib=lib,Ncpus=1L)
    if(!requireNamespace(p,quietly=TRUE)) stop('R dependency failed to install/load: ',p)
  }
  provenance <- jsonlite::fromJSON('packages/provenance.json',simplifyVector=FALSE)
  for(n in names(provenance$archives)) stopifnot(digest::digest(file=file.path('packages',n),algo='sha256',serialize=FALSE)==provenance$archives[[n]])
  for(archive in c('susieR_0.16.6.tar.gz','susieRobust_0.0.0.9015.tar.gz')) {
    # Load GCC's math.h wrapper before Rmath.h defines beta -> Rf_beta.
    # cmath alone leaves math.h's later "using std::beta" unprotected.
    writeLines(c(inherited,link,if(startsWith(archive,'susieR_')) 'PKG_CPPFLAGS += -include math.h'),flags)
    cat('Installing pinned archive:',archive,'\n')
    status <- system2(file.path(R.home('bin'),'R'),c('CMD','INSTALL',shQuote(paste0('--library=',lib)),shQuote(file.path('packages',archive))))
    if(status!=0L) stop('Installation failed: ',archive)
  }
  unlink(flags)
  cat('Installation complete; run setup_R.R --record-only in a fresh R process.\n')
}
