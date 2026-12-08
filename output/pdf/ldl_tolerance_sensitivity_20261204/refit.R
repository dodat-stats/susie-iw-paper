# Refit the observed in-sample data using the manuscript's initialization seeds.
out <- 'output/pdf/ldl_tolerance_sensitivity_20261204'
template <- 'susieRobust-main/AoU-30-loci/54_ldl_simulation_matched/template'
source(file.path(template, 'simulation_fit.R'))
source(file.path(out, 'read_ldlr_inputs.R'))
source(file.path(out, 'read_lpa_inputs.R'))
stopifnot(as.character(packageVersion('susieRobust')) == '0.0.0.9015',
          as.character(packageVersion('susieR')) == '0.16.6')
RhpcBLASctl::blas_set_num_threads(1)
RhpcBLASctl::omp_set_num_threads(1)
settings <- read_json(file.path(template, 'simulation_config.json'))$fitting
for (locus in c('LDLR-SMARCA4', 'LPA')) {
  if (locus == 'LDLR-SMARCA4') {
    d <- read_ldlr_panel('AoU-results/LDL/LDLR_SMARCA4_inputs_rep001', 'in_sample_adjusted')
    N <- d$n_gwas
    seed <- 20261203L + 30000L
  } else {
    d <- read_lpa_inputs('AoU-results/LDL/LPA_in_sample_inputs')
    N <- d$N
    seed <- 221305703L
  }
  stopifnot(identical(rownames(d$R), d$associations$variant_id))
  fits <- list()
  for (label in c('RSS', 'IW_original', 'IW_tight')) {
    cfg <- settings
    if (label == 'IW_tight') cfg$iw_tol <- 1e-8
    method <- if (label == 'RSS') 'RSS' else 'IW'
    set.seed(seed)
    fit <- fit_model(method, d$v, d$R, N, 'in_sample', cfg)
    fits[[label]] <- compact_fit(fit, nrow(d$R))
  }
  saveRDS(list(a=d$associations, fits=fits), file.path(out, paste0(locus, '_refits.rds')))
}
