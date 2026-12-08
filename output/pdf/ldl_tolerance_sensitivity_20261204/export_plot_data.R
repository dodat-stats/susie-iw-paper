# Reuse saved fits only. No estimation or modification of scientific inputs.
out <- 'output/pdf/ldl_tolerance_sensitivity_20261204'
cases <- list()
for (locus in c('LDLR-SMARCA4', 'LPA')) {
  cases[[locus]] <- readRDS(file.path(out, paste0(locus, '_refits.rds')))
}
rows<-list();traces<-list();summaries<-list()
for(locus in names(cases)) {
  z<-cases[[locus]]; rss5<-z$fits$RSS$sets$cs[[which(z$fits$RSS$sets$cs_index==5)]]
  for(method in names(z$fits)) {
    f<-z$fits[[method]];p<-length(f$pip);stopifnot(p==nrow(z$a))
    cs<-rep(NA_integer_,p)
    for(k in seq_along(f$sets$cs)) cs[f$sets$cs[[k]]]<-f$sets$cs_index[k]
    rows[[length(rows)+1]]<-data.frame(locus,method,index=seq_len(p),
      variant_id=z$a$variant_id,PIP=f$pip,cs,rss_fifth=seq_len(p)%in%rss5)
    summaries[[length(summaries)+1]]<-data.frame(locus,method,n_cs=length(f$sets$cs),
      iterations=f$niter,eta0=if(method=='RSS')NA else f$eta0,
      lambda=f$selected_lambda,converged=f$converged)
    if(method!='RSS') {
      ms<-f$diagnostics$multistart
      for(i in seq_along(ms$traces)) {
        t<-ms$traces[[i]]
        traces[[length(traces)+1]]<-data.frame(locus,method,start=ms$history$initial_eta0[i],
          iteration=t$iteration,elbo=t$elbo,selected=ms$history$selected[i])
      }
    }
  }
  for(i in 1:4) {
    old<-z$fits$IW_original$diagnostics$multistart$traces[[i]]$elbo
    tight<-z$fits$IW_tight$diagnostics$multistart$traces[[i]]$elbo
    stopifnot(max(abs(old-head(tight,length(old))))<1e-8)
  }
  tight5<-z$fits$IW_tight$sets$cs[[which(z$fits$IW_tight$sets$cs_index==5)]]
  stopifnot(all(rss5%in%tight5))
}
for(n in c('rows','traces','summaries'))write.table(do.call(rbind,get(n)),
  file.path(out,paste0(n,'.tsv')),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
cat('PASS: original IW trajectories equal prefixes of tight trajectories; fifth RSS sets recovered.\n')
