root <- normalizePath('.')
lib <- file.path(root,'r-library')
dir.create(lib,showWarnings=FALSE)
.libPaths(c(lib,.libPaths()))
envpath <- file.path(root,'.environment/r.json')
packages <- c('finimom','roptim','Rcpp','RcppArmadillo','RSpectra','RcppEigen','jsonlite')
snapshot <- function() list(R=as.character(getRversion()),
  packages=setNames(lapply(packages,function(p) as.character(packageVersion(p))),packages),
  BLAS=unname(extSoftVersion()[['BLAS']]))
if (file.exists(envpath)) {
  expected <- jsonlite::read_json(envpath,simplifyVector=FALSE)
  stopifnot(identical(snapshot(),expected))
  cat('Existing isolated installation verified; no reinstall.\n')
} else {
  deps <- c('Rcpp','RcppArmadillo','RcppEigen','RSpectra','jsonlite')
  for (p in deps) if (!requireNamespace(p,quietly=TRUE))
    install.packages(p,lib=lib,repos='https://cloud.r-project.org',Ncpus=1)
  # Bundle the same roptim source used in the local native-code validation.
  install.packages(file.path(root,'packages/roptim_0.1.7.tar.gz'),repos=NULL,type='source',lib=lib)
  install.packages(file.path(root,'packages/finimom_0.3.1_55e31b0.tar.gz'),repos=NULL,type='source',lib=lib)
  stopifnot(as.character(packageVersion('finimom'))=='0.3.1',
            normalizePath(find.package('finimom'))==normalizePath(file.path(lib,'finimom')))
  dir.create(dirname(envpath),showWarnings=FALSE)
  jsonlite::write_json(snapshot(),envpath,auto_unbox=TRUE,pretty=TRUE)
}
