ldl_library <- function() Sys.getenv('LDL_MATCHED_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-simulation-matched',paste0('R-',getRversion()),'library'))
old_library <- function() Sys.getenv('AOU_LDL_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-three',paste0('R-',getRversion()),'library'))
.libPaths(c(ldl_library(),old_library(),.libPaths()))
environment_record <- function() {
  stopifnot(as.character(packageVersion('susieR'))=='0.16.6',as.character(packageVersion('susieRobust'))=='0.0.0.9015')
  provenance <- jsonlite::fromJSON('packages/provenance.json')
  for(n in names(provenance$archives)) stopifnot(digest::digest(file=file.path('packages',n),algo='sha256',serialize=FALSE)==provenance$archives[[n]])
  receipt <- file.path(ldl_library(),'matched_archive_receipt.json')
  if(!file.exists(receipt) || !identical(jsonlite::fromJSON(receipt),provenance$archives)) stop('Run bash setup.sh: pinned package installation not verified')
  packages <- c('susieR','susieRobust','jsonlite','digest','matrixStats','mixsqp','Rfast','cpp11','cpp11armadillo')
  list(R=as.character(getRversion()),packages=setNames(lapply(packages,function(p)as.character(packageVersion(p))),packages),
    archives=provenance$archives,
    susieR_functions=setNames(lapply(c('susie_ss','susie_get_cs','susie_get_pip'),function(f)digest::digest(body(get(f,asNamespace('susieR'))),algo='sha256')),c('susie_ss','susie_get_cs','susie_get_pip')),
    IW_functions=setNames(lapply(c('susie_iw','iw_fit','iw_fit_multistart'),function(f)digest::digest(body(get(f,asNamespace('susieRobust'))),algo='sha256')),c('susie_iw','iw_fit','iw_fit_multistart')))
}
if(sys.nframe()==0L) {
  now <- environment_record();action <- commandArgs(TRUE)[1]
  if(file.exists('environment.json')) {
    if(!identical(jsonlite::fromJSON('environment.json',simplifyVector=FALSE),now)) stop('R environment changed since this run was frozen')
  } else if(identical(action,'record')) {
    writeLines(jsonlite::toJSON(now,auto_unbox=TRUE,pretty=TRUE),'environment.json')
  } else stop('Environment not recorded; run setup.sh first')
  cat('PASS: simulation package versions and pinned archives verified\n')
}
