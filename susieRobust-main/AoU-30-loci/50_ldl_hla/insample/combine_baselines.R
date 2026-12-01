source('analysis_config.R')
refs <- list()
for(locus in available_loci) {
  file <- file.path('baseline_exports',locus,'silver_reference.rds')
  if(file.exists(file)) refs[[locus]] <- readRDS(file)
}
x <- list(schema='ldl-silver-reference-v1',reference_method='in_sample_adjusted_RSS',
          scope='reported purity-filtered single effects; full SNP support',references=refs)
saveRDS(x,'../reports/ldl_hla64_silver_reference.rds',compress='xz')
