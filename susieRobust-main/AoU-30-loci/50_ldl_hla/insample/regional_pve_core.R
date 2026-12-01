# Model-based PVE on the observed standardized phenotype scale (yty/N=1).
# All fitted components are included, irrespective of CS reporting/purity.
regional_pve <- function(fit,R,v,effects=seq_len(nrow(fit$alpha))) {
  p <- length(v)
  stopifnot(is.matrix(R),identical(dim(R),c(p,p)),
    ncol(fit$alpha)==p,identical(dim(fit$alpha),dim(fit$mu)),
    identical(dim(fit$mu),dim(fit$mu2)),all(is.finite(R)),all(is.finite(v)),
    max(abs(diag(R)-1))<1e-6,max(abs(R-t(R)))<1e-7,
    all(is.finite(fit$alpha)),all(is.finite(fit$mu)),all(is.finite(fit$mu2)),
    all(abs(rowSums(fit$alpha)-1)<1e-8),
    all(fit$alpha>=0 & fit$alpha<=1),
    all(fit$mu2>=fit$mu^2-1e-10),
    length(fit$X_column_scale_factors)==p,all(fit$X_column_scale_factors==1))
  A <- fit$alpha[effects,,drop=FALSE]
  M <- A*fit$mu[effects,,drop=FALSE]
  b <- colSums(M)
  plugin <- drop(crossprod(b,R%*%b))
  correction <- sum(sweep(A*fit$mu2[effects,,drop=FALSE],2,diag(R),'*'))-
                sum((M%*%R)*M)
  stopifnot(is.finite(plugin),plugin>=-1e-10,is.finite(correction),correction>=-1e-10)
  c(posterior_mean_regional_pve=plugin+correction,
    posterior_mean_effects_plugin_pve=plugin,
    posterior_variance_correction=correction,
    training_r_squared=2*sum(b*v)-plugin)
}
