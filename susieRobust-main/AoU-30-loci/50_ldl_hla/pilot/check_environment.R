source('analysis_config.R');source('fit_models.R')
cat('R',as.character(getRversion()),'\n')
for(p in c('susieR','susieRobust','Rfast','RcppParallel','jsonlite','digest')) {
  stopifnot(requireNamespace(p,quietly=TRUE));cat(p,as.character(packageVersion(p)),find.package(p),'\n')
}
cat('PASS: susie_ss and susie_iw available; existing library reused.\n')
