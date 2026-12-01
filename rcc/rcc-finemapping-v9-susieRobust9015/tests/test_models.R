.libPaths(c(Sys.getenv('RCC_R_LIBRARY',unset=file.path(getwd(),'r-library')),.libPaths()))
source('fit.R');source('r_environment.R');env <- r_environment()
cfg <- read_json('config.json')$fitting
stopifnot(formals(susieRobust::susie_iw)$max_iter==200)
set.seed(20261103);N <- 200000;p <- 24L
A <- matrix(rnorm(18*p),18,p);R0 <- cor(A);R <- .8^abs(outer(seq_len(p),seq_len(p),'-'))
b <- rep(0,p);b[c(4,15,20)] <- c(1,-.6,.4);b <- b*sqrt(.005/(.995*sum(b*(R%*%b))))
v <- drop(R%*%b+t(chol(R))%*%rnorm(p)/sqrt(N));z <- sqrt(N)*v
rss_methods <- c('RSS','RSS_weak','RSS_shrinkage')
expected_lambda <- c(0,.001,suppressMessages(susieR::estimate_s_rss(z,R0,method='null-mle')))
trace('susie_ss',where=asNamespace('susieR'),print=FALSE,
 tracer=quote(assign('.v9_rss_args',list(XtX=XtX,Xty=Xty,max_iter=max_iter,tol=tol,estimate_prior_method=estimate_prior_method,residual_variance=residual_variance),.GlobalEnv)))
fits <- list()
for (i in seq_along(rss_methods)) {
 m <- rss_methods[i];x <- suppressWarnings(fit_model(m,v,R0,N,'ref_250',cfg));fits[[m]] <- x
 C <- (1-expected_lambda[i])*R0+expected_lambda[i]*diag(p)
 stopifnot(max(abs(.v9_rss_args$XtX-N*C))<1e-8,
   max(abs(.v9_rss_args$Xty-N*v))<1e-10,
   .v9_rss_args$max_iter==100,.v9_rss_args$tol==1e-4,
   .v9_rss_args$estimate_prior_method=='optim',.v9_rss_args$residual_variance==1,
   x$rss_ridge==expected_lambda[i],x$niter<=100)
 # Fixed ridge stays .001 for the in-sample benchmark too.
 if(m=='RSS_weak') stopifnot(fit_model(m,v,R,N,'in_sample',cfg)$rss_ridge==.001)
}
untrace('susie_ss',where=asNamespace('susieR'))
# A fully consistent singular case gives a near-zero estimate: no 1e-4 floor.
vc <- drop(R0%*%b)
y <- suppressWarnings(fit_model('RSS_shrinkage',vc,R0,N,'in_sample',cfg))
stopifnot(y$lambda_hat<1e-4,y$rss_ridge==y$lambda_hat)
trace('susie_iw',where=asNamespace('susieRobust'),print=FALSE,
 tracer=quote(assign('.v9_iw_args',list(max_iter=max_iter,tol=tol,eta0_init=eta0_init),.GlobalEnv)))
for(m in c('IW','IW100')) {
 fits[[m]] <- suppressWarnings(fit_model(m,v,R0,N,'ref_250',cfg))
 stopifnot(.v9_iw_args$max_iter==200,.v9_iw_args$tol==1e-4,
   all(fits[[m]]$diagnostics$multistart$history$iterations<=200))
}
untrace('susie_iw',where=asNamespace('susieRobust'))
for(x in fits) {
 stopifnot(length(x$pip)==p,all(is.finite(x$pip)),is.logical(x$converged),all(x$pip>=0 & x$pip<=1))
 for(cs in x$sets$cs) stopifnot(min(abs(R0[cs,cs,drop=FALSE]))>=.5)
}
h <- fits$IW$diagnostics$multistart$history
stopifnot(identical(as.numeric(h$initial_eta0),c(100,1000,5000,10000)),sum(h$selected)==1)
pool <- which(h$eligible);if(!length(pool)) pool <- which(is.finite(h$elbo))
stopifnot(which(h$selected)==pool[which.max(h$elbo[pool])])
h100 <- fits$IW100$diagnostics$multistart$history
stopifnot(nrow(h100)==1,h100$initial_eta0==100,abs(h$elbo[1]-h100$elbo)<1e-7)
check <- function(x) {
 if(is.language(x)||is.environment(x)) stop('Unstripped call/environment')
 if(is.matrix(x)&&identical(dim(x),c(p,p))) stop('LD-sized matrix retained')
 if(is.list(x)) invisible(lapply(x,check))
}
for(x in fits) check(compact_fit(x,p))
cat('PASS: actual RSS matrices (zero, .001, null-MLE), score-scale lambda estimation without floor, RSS=100/IW=200, exact purity, single/multistart agreement, selection, and dense-matrix stripping.\n')
