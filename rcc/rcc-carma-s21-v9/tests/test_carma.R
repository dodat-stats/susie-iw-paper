.libPaths(c(Sys.getenv('RCC_R_LIBRARY',unset='r-library'),.libPaths()))
source('fit.R');source('carma.R');source('r_environment.R');invisible(r_environment())
cfg <- read_json('config.json');p <- 30L;N <- cfg$simulation$n_gwas
R <- toeplitz(.5^(0:(p-1L)));z <- 18*R[,8]+11*R[,22]
log <- tempfile();set.seed(71)
a <- carma_native(z,R,cfg$carma,log);rng_a <- .Random.seed
args <- cfg$carma;args$source_commit_prefix <- NULL;args$lambda.list <- list(args$lambda);args$lambda <- NULL
args$z.list <- list(z);args$ld.list <- list(R);args['output.labels'] <- list(NULL)
set.seed(71);con <- file(tempfile(),'w');sink(con)
b <- tryCatch(do.call(CARMA::CARMA,args)[[1L]],finally={sink();close(con)})
stopifnot(identical(rng_a,.Random.seed),identical(a$pip,as.numeric(b$PIPs)),
  identical(a$sets,b[['Credible set']][[2]]),identical(a$removed,sort(unique(as.integer(b$Outliers$Index)))))
# Force a non-contiguous retained panel to verify mapping independently of
# whether the native small example happens to flag an outlier.
tab <- data.frame(v=z/sqrt(N));fake <- a;fake$removed <- c(2L,8L,15L)
x <- carma_downstream(fake,tab,R,N,'ref_250',cfg$fitting)
keep <- setdiff(seq_len(p),fake$removed)
y <- fit_model('RSS',tab$v[keep],R[keep,keep],N,'ref_250',cfg$fitting)
stopifnot(all(x$pip[fake$removed]==0),isTRUE(all.equal(x$pip[keep],y$pip)),
  identical(x$sets,unname(lapply(y$sets$cs,function(s) keep[s]))),y$rss_ridge==0)
cat('PASS: native CARMA output and RNG unchanged; exact downstream SNP mapping and no ridge.\n')
