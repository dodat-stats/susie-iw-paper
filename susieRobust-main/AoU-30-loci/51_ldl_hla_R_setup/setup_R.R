# Optional: existing SORT1 installations are reused. Stop at the first failed package.
lib<-Sys.getenv('AOU_LDL_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-three',paste0('R-',getRversion()),'library'))
dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=600)
dir.create('install-logs',showWarnings=FALSE)
ensure_package<-function(p) {
  if(!requireNamespace(p,quietly=TRUE)) install.packages(p,lib=lib,Ncpus=1L,keep_outputs='install-logs')
  if(!requireNamespace(p,quietly=TRUE)) stop('Installation failed: ',p,
    '. Stopping before dependent packages. Inspect install-logs/',p,'.out',call.=FALSE)
}
for(p in c('Matrix','jsonlite','digest','matrixStats','reshape','mixsqp','crayon','ggplot2',
           'RcppParallel','Rfast','cpp11','cpp11armadillo')) ensure_package(p)
install_pinned<-function(pkg,version,expected_sha) {
  archive<-paste0(pkg,'_',version,'.tar.gz')
  stopifnot(digest::digest(file=archive,algo='sha256')==expected_sha)
  description<-file.path(lib,pkg,'DESCRIPTION')
  already<-file.exists(description)&&read.dcf(description)[1,'Version']==version
  if(!already) install.packages(archive,repos=NULL,type='source',lib=lib)
  if(!file.exists(description)) stop('Installation failed: ',pkg,call.=FALSE)
  stopifnot(read.dcf(description)[1,'Version']==version,requireNamespace(pkg,quietly=TRUE),
            as.character(packageVersion(pkg))==version)
}
install_pinned('susieR','0.16.6','ab5bf4bca0b827e144d4988cd635e7b571f7bfc53d5c0c5554e346d950948421')
install_pinned('susieRobust','0.0.0.9005','908ead9a30d551b48a223d2d04eae8401e2850959ebc1c51de00980db2b6bc76')
cat('PASS: pinned packages available in',lib,'\n')
