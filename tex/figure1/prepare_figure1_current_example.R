# Reconstruct a few existing T=200 draws exactly, then fit AIW on the same v.
# Change candidates below to inspect other replicates. Original simulation caches
# and all 100 datasets used in panel B remain unchanged.
library(susieRobust)
root <- normalizePath(".")
cache <- file.path(root,"tex/figure1/false_positive_cache_eur/T200")
example_dir <- file.path(root,"tex/figure1/current_example_cache")
dir.create(example_dir,recursive=TRUE,showWarnings=FALSE)
config <- readRDS(file.path(cache,"results_pair1.rds"))$config
candidates <- data.frame(ld_pair=c(1L,4L,2L),draw=c(16L,3L,5L))
results <- read.csv(file.path(root,"output/pdf/figure1-false-positive-sets/T200/per_fit_results.csv"))
rss_function <- getExportedValue("susieR",intersect(
  c("susie_ss","susie_suff_stat"),getNamespaceExports("susieR"))[1])
report_sets <- function(s,ld) {
  s$pip <- susieR::susie_get_pip(s)
  s$sets <- susieR::susie_get_cs(s,Xcorr=ld,coverage=config$coverage,
    min_abs_corr=config$min_abs_corr,n_purity=config$ld$J)
  s
}
for (i in seq_len(nrow(candidates))) {
  p <- candidates$ld_pair[i]; draw <- candidates$draw[i]
  path <- file.path(example_dir,sprintf("pair%d_draw%d.rds",p,draw))
  if(file.exists(path)) {message("Reuse ",path); next}
  ld <- readRDS(file.path(cache,paste0("ld_seed",p,".rds")))$ld
  R <- ld$R; R0 <- ld$R0; J <- config$ld$J; N <- config$ld$N
  spectrum <- eigen(R,symmetric=TRUE)
  seed <- as.integer(config$association_seed+p*1000L+draw)
  set.seed(seed)
  causal <- sort(sample.int(J,config$L_true)); beta <- numeric(J)
  beta[causal] <- sample(sqrt(seq_len(config$L_true)))*sample(c(-1,1),config$L_true,replace=TRUE)
  beta <- beta*sqrt(config$h2/((1-config$h2)*drop(crossprod(beta,R %*% beta))))
  v <- drop(R %*% beta+spectrum$vectors %*% (sqrt(pmax(spectrum$values,0)/N)*rnorm(J)))
  recorded <- results[results$ld_pair==p & results$draw==draw,]
  stopifnot(nrow(recorded)==4,identical(paste(causal,collapse=","),recorded$causal[1]),
    max(abs(beta[causal]-as.numeric(strsplit(recorded$causal_effects[1],",")[[1]])))<1e-10)
  message(sprintf("Fitting current example: LD pair %d, draw %d (seed %d)",p,draw,seed))
  fit <- susie_aiw(v=v,R0=R0,N=N,L=seq_len(config$L_max),
    keep_fits=TRUE,max_iter=config$max_iter,tol=config$tol,
    rss_ridge=config$rss_ridge,coverage=config$coverage,
    min_abs_corr=config$min_abs_corr,parameter_method="normal",verbose=TRUE)
  fit_in <- function(L) rss_function(
    XtX=N*((1-config$rss_ridge)*R+config$rss_ridge*diag(J)),Xty=N*v,yty=N,n=N,L=L,
    residual_variance=1,estimate_residual_variance=FALSE,
    scaled_prior_variance=.2,estimate_prior_variance=TRUE,standardize=FALSE,
    check_prior=FALSE,coverage=NULL,max_iter=config$max_iter,tol=config$tol,refine=FALSE)
  rss_in_max <- report_sets(fit_in(config$L_max),R)
  rss_in_3 <- report_sets(fit_in(config$L_true),R)
  rss_ref_max <- report_sets(fit$aiw$fits[[as.character(config$L_max)]],R0)
  rss_ref_3 <- report_sets(fit$aiw$fits[[as.character(config$L_true)]],R0)
  fit <- report_sets(fit,R0)
  candidates_fits <- list(rss_in_3,rss_in_max,rss_ref_3,rss_ref_max)
  for (k in 1:4) {
    s <- candidates_fits[[k]]
    stopifnot(length(s$sets$cs)==recorded$n_sets[k],
      sum(vapply(s$sets$cs,function(cs) !any(causal %in% cs),logical(1)))==recorded$n_false[k],
      isTRUE(s$converged)==recorded$converged[k])
  }
  example <- list(R=R,R0=R0,v=v,position=ld$position,beta=beta,causal=causal,
    fit=fit,rss_in_max=rss_in_max,rss_ref_max=rss_ref_max,
    rss_in_3=rss_in_3,rss_ref_3=rss_ref_3,N=N,N0=config$ld$N0,J=J,
    L_true=config$L_true,L_max=config$L_max,coverage=config$coverage,
    min_abs_corr=config$min_abs_corr,config=config,
    ld_pair=p,draw=draw,association_seed=seed,package_version=as.character(packageVersion("susieRobust")))
  saveRDS(example,path)
  message(sprintf("Saved: selected L=%d, reported sets=%d, all candidates converged=%s",
    fit$selected_L,length(fit$sets$cs),fit$diagnostics$all_candidates_converged))
}
# Inspect and export concise provenance for every candidate actually evaluated.
audit <- do.call(rbind,lapply(seq_len(nrow(candidates)),function(i) {
  x <- readRDS(file.path(example_dir,sprintf("pair%d_draw%d.rds",candidates$ld_pair[i],candidates$draw[i])))
  residual <- function(s,ld) sqrt(x$N)*drop(x$v-ld %*% colSums(s$alpha*s$mu))
  data.frame(ld_pair=x$ld_pair,draw=x$draw,seed=x$association_seed,
    causal=paste(x$causal,collapse=","),selected_L=x$fit$selected_L,
    selected_sets=length(x$fit$sets$cs),
    selected_false_sets=sum(vapply(x$fit$sets$cs,function(s) !any(x$causal %in% s),logical(1))),
    selected_power=mean(x$causal %in% unlist(x$fit$sets$cs)),
    all_candidates_converged=x$fit$diagnostics$all_candidates_converged,
    rms_z_in=sqrt(mean(residual(x$rss_in_3,x$R)^2)),
    rms_z_ref=sqrt(mean(residual(x$rss_ref_3,x$R0)^2)))
}))
write.csv(audit,file.path(example_dir,"candidate_audit.csv"),row.names=FALSE)
print(audit,row.names=FALSE)
