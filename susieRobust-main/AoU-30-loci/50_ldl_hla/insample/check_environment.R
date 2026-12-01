# Checks the same library and exact model-package versions used by workers.
source('fit_models.R');source('analysis_config.R')
stopifnot(is.function(susieRobust::susie_iw),
          'susie_ss' %in% getNamespaceExports('susieR') ||
          'susie_suff_stat' %in% getNamespaceExports('susieR'))
cat('R:',as.character(getRversion()),'\n')
for(p in c('susieR','susieRobust','Rfast','RcppParallel','jsonlite','digest')) {
  if(!requireNamespace(p,quietly=TRUE)) stop('Package cannot be loaded: ',p)
  cat(p,as.character(packageVersion(p)),find.package(p),'\n')
}
cat('PASS: existing packages can be reused; no installation requested.\n')
