source('fit.R')
stopifnot(as.character(packageVersion('susieR'))=='0.16.6')
cfg <- read_json('config.json')$fitting
N <- 200000;p <- 40L;R <- outer(seq_len(p),seq_len(p),function(i,j) .8^abs(i-j))
set.seed(9016);noise <- as.numeric(t(chol(R))%*%rnorm(p))/sqrt(N)
cases <- list(null=rep(0,p),weak=noise,one=noise+R[,7]*.06,
              multiple=noise+R[,7]*.06-R[,30]*.05)
for(name in names(cases)) {
  v <- cases[[name]]
  x <- fit_ser(v,R,N,'ref_5000',cfg)
  direct <- susieR::susie_ss(XtX=N*R,Xty=N*v,yty=N,n=N,L=1,
    residual_variance=1,estimate_residual_variance=FALSE,standardize=FALSE,
    estimate_prior_variance=TRUE,estimate_prior_method='optim',scaled_prior_variance=.2,
    max_iter=100,tol=1e-4,convergence_method='elbo',coverage=NULL,check_prior=FALSE,refine=FALSE)
  stopifnot(isTRUE(x$converged),x$niter<=100,x$L==1,x$rss_ridge==0,
    max(abs(x$pip-susieR::susie_get_pip(direct)))<1e-12,
    identical(x$elbo,direct$elbo))
  V <- as.numeric(x$V)
  logbf <- -.5*log1p(N*V)+.5*(N*v)^2*V/(1+N*V)
  exact_alpha <- exp(logbf-max(logbf));exact_alpha <- exact_alpha/sum(exact_alpha)
  stopifnot(max(abs(as.numeric(x$alpha)-exact_alpha))<1e-10)
  cat('PASS:',name,'native SER and Gaussian Bayes factors; iterations',x$niter,'\n')
}
# Observe the actual public-function arguments for the original L=10 baseline
# and SER. The same frozen implementation must send every other argument unchanged.
captured <- list()
trace('susie_ss',where=asNamespace('susieR'),print=FALSE,tracer=quote({
  args <- as.list(match.call())[-1L]
  captured[[length(captured)+1L]] <<- mget(names(args),envir=environment(),inherits=FALSE)
}))
invisible(suppressWarnings(fit_model('RSS',cases$one,R,N,'ref_5000',cfg)))
invisible(fit_ser(cases$one,R,N,'ref_5000',cfg))
untrace('susie_ss',where=asNamespace('susieR'))
stopifnot(length(captured)==2,captured[[1]]$L==10,captured[[2]]$L==1)
captured[[1]]$L <- captured[[2]]$L
stopifnot(identical(captured[[1]],captured[[2]]))
cat('PASS: every native RSS argument matches the v9 L=10 baseline except L.\n')

impure <- fit_ser(rep(.05,p),diag(p),N,'in_sample',cfg)
stopifnot(length(impure$sets$cs)==0)
unfiltered <- susieR::susie_get_cs(impure,Xcorr=diag(p),coverage=.95,min_abs_corr=0,n_purity=p)
stopifnot(length(unfiltered$cs)==1,length(unfiltered$cs[[1]])>1)
singular <- R;singular[,2]<-singular[,1];singular[2,]<-singular[1,]
v <- cases$one;v[2]<-v[1]
x <- fit_ser(v,singular,N,'ref_250',cfg)
stopifnot(isTRUE(x$converged),all(is.finite(x$pip)))
cat('PASS: purity can remove the SER set; singular LD is accepted.\n')

tmp <- tempfile();dir.create(tmp)
tab <- data.frame(study_variant_index=seq_len(p)*2L)
write.table(data.frame(study_variant_index=tab$study_variant_index,pip=x$pip),
  file.path(tmp,'pip.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write_json(list(study_sets=unname(lapply(x$sets$cs,function(s) as.list(tab$study_variant_index[s])))),file.path(tmp,'sets.json'))
job <- list(fallback_audit=list(pip=file.path(tmp,'pip.tsv'),sets=file.path(tmp,'sets.json'),method='IW100',tolerance=1e-8))
stopifnot(isTRUE(fallback_audit(x,tab,job)$fallback_validation_passed))
unlink(tmp,recursive=TRUE)
cat('PASS: independent saved-PIP / study-index CS audit.\n')
