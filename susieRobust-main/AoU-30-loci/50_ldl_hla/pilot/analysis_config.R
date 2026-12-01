python <- Sys.getenv('AOU_PYTHON', unset='python3')
fit_settings <- list(L_max=10L, coverage=.95, min_abs_corr=.5, max_iter=2000L, tol=1e-4,
                     eta0_init=c(100,1000,5000,10000), max_fit_memory_gib=36)
methods <- c('RSS','IW')
reference_sizes <- c(5000L,1500L,500L)
available_loci <- c('HLA_LDL')
