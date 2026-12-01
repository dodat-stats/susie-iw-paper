# Fit each method to the same residual-variance-one marginal associations.
`%||%` <- function(x,y) if(is.null(x)||!length(x)) y else x
read_json <- function(p) jsonlite::fromJSON(p,simplifyVector=FALSE)
sha <- function(p) digest::digest(file=p,algo='sha256',serialize=FALSE)
write_json <- function(x,p) {
  tmp <- paste0(p,'.',Sys.getpid(),'.partial')
  writeLines(jsonlite::toJSON(x,auto_unbox=TRUE,null='null',na='null',digits=NA,pretty=TRUE),tmp)
  if(!file.rename(tmp,p)) stop('Atomic JSON write failed')
}
commit <- function(d,files,status) write_json(list(files=setNames(lapply(files,function(x) sha(file.path(d,x))),files),status=status),file.path(d,'complete.json'))
load_ld <- function(path,p) {
  con <- file(path,'rb');on.exit(close(con));x <- readBin(con,'double',n=as.double(p)*p,size=8,endian='little')
  if(length(x)!=as.double(p)*p) stop('Wrong LD dimensions')
  R <- matrix(x,p,p,byrow=TRUE)
  stopifnot(all(is.finite(R)),max(abs(R-t(R)))<1e-8,max(abs(diag(R)-1))<1e-8);R
}
fit_model <- function(method,v,R,N,panel,cfg) {
  L <- min(as.integer(cfg$L_max),ncol(R)-1L)
  if(method %in% c('IW','IW100')) {
    args <- list(v=v,R0=R,N=N,L=L,track_fit=TRUE,
      eta0_init=as.numeric(unlist(cfg$eta0_initializations)),
      max_iter=cfg$iw_max_iter,tol=cfg$iw_tol,
      coverage=cfg$coverage,min_abs_corr=cfg$min_abs_corr,
      scaled_prior_variance=cfg$scaled_prior_variance,
      lambda_min=cfg$lambda_min,lambda_max=cfg$lambda_max,
      eta0_bounds=as.numeric(unlist(cfg$eta0_bounds)),
      ser_fallback=cfg$ser_fallback,partition_ser=cfg$partition_ser,
      optimizer_starts=cfg$iw_optimizer_starts,estimate_prior_variance=TRUE,
      purity_matrix='R0')
    if(method=='IW100') args$eta0_init <- cfg$iw100_eta0_init
    # Explicit v9 limit: 200 iterations for every initialization.
    return(do.call(susieRobust::susie_iw,args))
  }
  stopifnot(method %in% c('RSS','RSS_weak','RSS_shrinkage'))
  lambda_started <- proc.time()[3]
  ridge <- switch(method, RSS=0, RSS_weak=cfg$rss_fixed_lambda,
    RSS_shrinkage=suppressMessages(susieR::estimate_s_rss(
      z=sqrt(N)*v,R=R,method='null-mle')))
  # z is already on the Gaussian score scale. Supplying n to this helper
  # would apply a second, inappropriate Wald/PVE adjustment.
  stopifnot(length(ridge)==1L,is.finite(ridge),ridge>=0,ridge<=1)
  lambda_seconds <- unname(proc.time()[3]-lambda_started)
  Rfit <- if(method=='RSS') R else (1-ridge)*R+ridge*diag(nrow(R))
  # Working Gaussian sufficient statistics; yty is an additive likelihood constant
  # when residual variance is fixed. It is not an observed phenotype variance.
  x <- susieR::susie_ss(XtX=N*Rfit,Xty=N*v,yty=N,n=N,L=L,
    residual_variance=1,estimate_residual_variance=FALSE,standardize=FALSE,
    estimate_prior_variance=TRUE,estimate_prior_method='optim',scaled_prior_variance=cfg$scaled_prior_variance,
    max_iter=cfg$rss_max_iter,tol=cfg$rss_tol,convergence_method='elbo',
    coverage=NULL,check_prior=FALSE,refine=FALSE)
  x$pip <- susieR::susie_get_pip(x)
  x$sets <- susieR::susie_get_cs(x,Xcorr=R,coverage=cfg$coverage,
    min_abs_corr=cfg$min_abs_corr,n_purity=ncol(R))
  x$L <- L;x$rss_ridge <- ridge;x$selected_lambda <- ridge
  x$lambda_hat <- if(method=='RSS_shrinkage') ridge else NA_real_
  x$lambda_estimation_seconds <- if(method=='RSS_shrinkage') lambda_seconds else 0
  x
}
compact_fit <- function(x,p) {
  if(is.language(x)||is.function(x)||is.environment(x)) return(NULL)
  if(is.matrix(x)&&identical(dim(x),c(as.integer(p),as.integer(p)))) return(NULL)
  if(!is.list(x)) return(x)
  a <- attributes(x);y <- lapply(x,compact_fit,p=p);attributes(y) <- a;y
}
