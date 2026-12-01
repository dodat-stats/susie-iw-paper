# Native FiniMOM; no changes to its R/C++ implementation or returned sets.
fit_finimom <- function(v, R, N, in_sample, seed, cfg) {
  finimom::finimom(beta=v, se=rep(1/sqrt(N), length(v)), eaf=NULL, R=R, n=N,
    insampleLD=in_sample, standardize=FALSE, maxsize=cfg$maxsize,
    niter=cfg$niter, burnin=cfg$burnin, seed=seed, pip=TRUE, cs=TRUE,
    cs_level=cfg$cs_level, clump=cfg$clump, clump_r2=cfg$clump_r2,
    check_ld=if (in_sample) cfg$check_ld_in_sample else cfg$check_ld_reference,
    ala=cfg$ala, purity=NULL, verbose=FALSE)
}

summarize_native <- function(fit, p) {
  pp <- finimom::get_pips(fit$samples)
  stopifnot(identical(as.integer(pp[,1]), seq_len(p)),
            isTRUE(all.equal(as.numeric(pp[,2]), as.numeric(fit$pip), tolerance=0)),
            all(is.finite(fit$pip)), all(fit$pip >= 0 & fit$pip <= 1))
  sets <- lapply(fit$sets, function(x) {
    stopifnot(length(x)>0, all(is.finite(x)), all(x==as.integer(x)),
              all(x>=1 & x<=p), !anyDuplicated(x))
    as.integer(x)-1L
  })
  sizes <- fit$samples[[2]]
  m <- floor(length(sizes)/2)
  stopifnot(m>0, length(sizes) == nrow(fit$samples[[1]]))
  a <- seq_len(m); b <- seq.int(m+1L, length(sizes))
  # Descriptive within-chain checks, not a convergence certificate.
  cluster_pip1 <- colMeans(fit$samples[[1]][a,,drop=FALSE] != 0)
  cluster_pip2 <- colMeans(fit$samples[[1]][b,,drop=FALSE] != 0)
  grid <- seq_len(max(sizes))
  freq <- function(x) as.numeric(table(factor(x, levels=grid)))/length(x)
  list(sets=sets, diagnostics=list(
    retained_samples=length(sizes), modal_model_size=as.integer(names(which.max(fit$signals))),
    model_size_probabilities=as.list(fit$signals),
    model_size_mean=mean(sizes), model_size_changes=sum(diff(sizes)!=0),
    model_size_half_total_variation=sum(abs(freq(sizes[a])-freq(sizes[b])))/2,
    maximum_cluster_pip_half_difference=max(abs(cluster_pip1-cluster_pip2)),
    convergence_assessed=FALSE))
}
