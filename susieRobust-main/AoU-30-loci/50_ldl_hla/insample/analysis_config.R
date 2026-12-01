python <- Sys.getenv('AOU_PYTHON', unset='python3')
fit_run_id <- 'ldl_hla64_insample_tol1e4_v1'
fit_settings <- list(L_max=10L, coverage=.95, min_abs_corr=.5, max_iter=2000L,tol=1e-4,
                     eta0_init=c(100,1000,5000,10000), max_fit_memory_gib=36)
methods <- c('RSS','IW')
panels <- 'in_sample_adjusted'
available_loci <- c('HLA_LDL')
parse_model_args <- function(a=character()) {
  if(length(a)!=3L || !a[1] %in% methods || a[2]!='in_sample_adjusted' || !a[3] %in% available_loci)
    stop('Usage: Rscript run_models.R RSS|IW in_sample_adjusted HLA_LDL')
  list(method=a[1],panel=a[2],locus=a[3])
}
