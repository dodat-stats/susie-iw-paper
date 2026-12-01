# Reuse the previous Figure 1 data and RSS fits; fit current multistart IW.
library(susieRobust)
root <- normalizePath(".")
out <- file.path(root, "output/pdf/figure1-three-panel-draft")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
source_file <- file.path(root,"tex/figure1/current_example_cache/pair4_draw3.rds")
x <- readRDS(source_file)
cache <- file.path(out,"IW-multistart.rds")
settings <- list(L=10, eta0_init=c(100,1000,5000,10000), max_iter=200,
                 tol=1e-4, track_fit=TRUE, verbose=TRUE)
if (!file.exists(cache)) {
  fit <- do.call(susie_iw,c(list(v=x$v,R0=x$R0,N=x$N),settings))
  saveRDS(list(fit=fit, settings=settings, data_md5=unname(tools::md5sum(source_file)),
              version=as.character(packageVersion("susieRobust"))),cache)
}
saved <- readRDS(cache)
stopifnot(identical(saved$data_md5,unname(tools::md5sum(source_file))),
          identical(saved$settings,settings))
iw <- saved$fit
stopifnot(isTRUE(iw$converged), isTRUE(all.equal(as.numeric(iw$raw_fit$v),as.numeric(x$v))),
          isTRUE(all.equal(iw$call$R0,x$R0)))
fits <- list(A=x$rss_in_max,B=x$rss_ref_max,C=iw)
sets <- list(A=x$rss_in_max$sets$cs,B=x$rss_ref_max$sets$cs,C=iw$reported_sets)
dat <- data.frame(variant=seq_len(x$J),position=x$position,v=x$v,z=sqrt(x$N)*x$v,
                  causal=seq_len(x$J) %in% x$causal,beta=x$beta)
for (n in names(fits)) {
  dat[[paste0("pip_",n)]] <- fits[[n]]$pip
  dat[[paste0("cs_",n)]] <- 0L
  for (j in seq_along(sets[[n]])) dat[[paste0("cs_",n)]][sets[[n]][[j]]] <- j
}
write.csv(dat,file.path(out,"plot-data.csv"),row.names=FALSE)
summary <- do.call(rbind,lapply(names(fits),function(n) data.frame(panel=n,
  n_cs=length(sets[[n]]),n_false=sum(vapply(sets[[n]],function(s) !any(x$causal %in% s),logical(1))),
  causal_covered=sum(x$causal %in% unlist(sets[[n]])))))
write.csv(summary,file.path(out,"fit-summary.csv"),row.names=FALSE)
write.csv(iw$diagnostics$multistart$history,file.path(out,"IW-starts.csv"),row.names=FALSE)
# Matching submatrices around the causal SNPs for the small LD illustrations.
idx <- sort(unique(unlist(lapply(x$causal,function(j) seq(max(1,j-4),min(x$J,j+4))))))
write.csv(data.frame(variant=idx),file.path(out,"LD-display-indices.csv"),row.names=FALSE)
write.table(x$R[idx,idx],file.path(out,"LD-in-sample.csv"),sep=",",row.names=FALSE,col.names=FALSE)
write.table(x$R0[idx,idx],file.path(out,"LD-reference.csv"),sep=",",row.names=FALSE,col.names=FALSE)
writeLines(c(
  "Figure 1 three-panel draft. Dataset reused without modification.",
  paste("Source:",source_file),paste("Source MD5:",saved$data_md5),
  sprintf("LD pair %d; draw %d; association seed %d; N=%d; N0=%d; J=%d.",
          x$ld_pair,x$draw,x$association_seed,x$N,x$N0,x$J),
  paste("Causal SNPs:",paste(x$causal,collapse=", ")),
  "Panels A/B reuse the previous converged L=10 RSS fits (ridge 1e-4; tol .001; max_iter 1000).",
  "Panel C is newly fitted on the identical v and R0, with four eta0 starts and 200 iterations per start, following Online Methods.",
  paste("IW package version:",saved$version),
  sprintf("Selected IW eta0=%.8g; lambda=%.8g; fallback=%s.",iw$eta0,iw$selected_lambda,iw$diagnostics$fallback$used),
  "All panels show reported PIPs and 95% credible sets; minimum absolute correlation .5.",
  "The small A/B LD heatmaps show identical SNP subsets of the actual study/reference matrices (causal SNPs +/-4).",
  "The dashed stack in C represents LD uncertainty schematically, using faded reference tiles; it is not an estimated matrix or IW draws.",
  "Effect bars are schematic, placed at the highest-PIP variant in each reported CS; they are not posterior mean effect estimates.",
  "All association panels are identical signed scores z=sqrt(N)*v. The schematic multiplication suppresses scaling and sampling noise."
),file.path(out,"provenance.txt"))
print(summary)
print(iw$diagnostics$multistart$history)
