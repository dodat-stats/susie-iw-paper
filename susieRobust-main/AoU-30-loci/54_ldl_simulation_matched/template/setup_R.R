source('environment.R')
lib <- ldl_library();dir.create(lib,recursive=TRUE,showWarnings=FALSE)
.libPaths(c(lib,old_library(),.libPaths()))
# R CMD INSTALL is a separate R process. It does not inherit .libPaths()
# changes unless the same search paths are exported in the environment.
Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=600)
ensure <- function(p) {
  if(!requireNamespace(p,quietly=TRUE)) install.packages(p,lib=lib,Ncpus=1L)
  if(!requireNamespace(p,quietly=TRUE)) stop('Dependency installation failed: ',p)
}
for(p in c('jsonlite','digest','matrixStats','reshape','mixsqp','crayon','ggplot2','BH','RcppEigen','RcppParallel','Rfast','cpp11','cpp11armadillo')) ensure(p)
prov <- jsonlite::fromJSON('packages/provenance.json')
receipt <- file.path(lib,'matched_archive_receipt.json')
if(file.exists(receipt) && identical(jsonlite::fromJSON(receipt),prov$archives) &&
   all(file.exists(file.path(lib,c('susieR','susieRobust'),'DESCRIPTION')))) {
  cat('Pinned packages already installed in isolated library\n')
} else {
  flags <- tempfile(fileext='.Makevars')
  inherited <- Sys.getenv('R_MAKEVARS_USER',unset=path.expand('~/.R/Makevars'))
  inherited <- if(file.exists(inherited)) readLines(inherited,warn=FALSE) else character()
  Sys.setenv(R_MAKEVARS_USER=flags,MAKEFLAGS='-j1')
  for(archive in names(prov$archives)) {
    path <- file.path('packages',archive)
    stopifnot(digest::digest(file=path,algo='sha256',serialize=FALSE)==prov$archives[[archive]])
    writeLines(c(inherited,if(startsWith(archive,'susieR_')) 'PKG_CPPFLAGS += -include math.h'),flags)
    code <- system2(file.path(R.home('bin'),'R'),c('CMD','INSTALL',shQuote(paste0('--library=',lib)),shQuote(path)))
    if(code!=0L) stop('Pinned installation failed: ',archive)
  }
  unlink(flags)
  writeLines(jsonlite::toJSON(prov$archives,auto_unbox=TRUE,pretty=TRUE),receipt)
}
