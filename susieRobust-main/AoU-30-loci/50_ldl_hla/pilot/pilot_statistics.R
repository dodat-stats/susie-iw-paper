# Fixed SNP/replication intersections for fair across-size/method comparisons.
common_statistics<-function(d) {
  B<-dim(d$pip)[2];p<-dim(d$pip)[1];sizes<-dimnames(d$pip)$n_reference
  reps<-which(apply(d$status=='converged',1,all))
  count<-length(reps);mask<-rep(FALSE,p)
  if(count) mask<-apply(d$pip[,reps,,,drop=FALSE],1,function(x) all(is.finite(x)))
  # Use the same SNP universe for all sizes/methods and both distance targets.
  for(m in c('RSS','IW')) if(any(is.finite(d$baseline_pip[,m]))) mask<-mask & is.finite(d$baseline_pip[,m])
  selected<-which(mask);K<-length(selected);rows<-list();distances<-list();variant<-list()
  for(n in sizes) for(m in c('RSS','IW')) {
    x<-matrix(d$pip[selected,reps,n,m,drop=FALSE],nrow=K,ncol=count)
    variances<-if(count>=2L && K) apply(x,1,var) else rep(NA_real_,K)
    rows[[length(rows)+1L]]<-data.frame(locus=d$locus,n_reference=as.integer(n),method=m,
      p_full=p,p_common=K,replications_planned=B,replications_used=count,
      replication_ids=paste(reps,collapse=','),variance_denominator=if(count>=2L) count-1L else NA_integer_,
      sum_sample_variance=if(K && count>=2L) sum(variances) else NA_real_,
      mean_sample_variance=if(K && count>=2L) mean(variances) else NA_real_)
    if(K) variant[[length(variant)+1L]]<-data.frame(locus=d$locus,n_reference=as.integer(n),method=m,
      variant_id=d$variants$variant_id[selected],replications_used=count,
      variance_denominator=if(count>=2L) count-1L else NA_integer_,variance=variances)
    for(j in seq_along(reps)) {
      rss<-d$baseline_pip[selected,'RSS'];own<-d$baseline_pip[selected,m]
      rmse<-function(b) if(K && all(is.finite(b))) sqrt(mean((x[,j]-b)^2)) else NA_real_
      distances[[length(distances)+1L]]<-data.frame(locus=d$locus,replication=reps[j],
        n_reference=as.integer(n),method=m,p_common=K,
        rmse_to_insample_RSS=rmse(rss),rmse_to_own_insample=rmse(own))
    }
  }
  list(summary=do.call(rbind,rows),distance=do.call(rbind,distances),variance=do.call(rbind,variant),
       variant_ids=d$variants$variant_id[selected],replications=reps)
}

plot_pilot_summary<-function(d,s) {
  old<-par(no.readonly=TRUE);on.exit(par(old));par(mfrow=c(1,3),mar=c(4.4,4.5,3.2,.6))
  sizes<-dimnames(d$pip)$n_reference
  line_panel<-function(values,ylab,title,errors=NULL) {
    z<-unlist(values);z<-z[is.finite(z)]
    extent<-c(0,z)
    if(!is.null(errors)) extent<-c(extent,unlist(Map(`+`,values,errors)))
    extent<-extent[is.finite(extent)];lim<-range(extent)
    if(diff(lim)==0) lim<-lim+c(0,1)
    plot(1:3,rep(0,3),type='n',xaxt='n',ylim=lim+c(0,diff(lim)*.12),
         xlab='Reference sample size',ylab=ylab,main=title)
    axis(1,1:3,format(as.integer(sizes),big.mark=',',trim=TRUE))
    for(m in c('RSS','IW')) {
      col<-method_color(m);x<-1:3
      if(!is.null(errors)) {
        ok<-is.finite(values[[m]]) & is.finite(errors[[m]]) & errors[[m]]>0
        if(any(ok)) arrows(x[ok],pmax(0,values[[m]][ok]-errors[[m]][ok]),x[ok],
                           values[[m]][ok]+errors[[m]][ok],angle=90,code=3,length=.035,col=col)
      }
      lines(x,values[[m]],type='o',pch=21,bg='white',col=col,lwd=1.4)
    }
  }
  paired<-apply(d$status=='converged',1:2,all)
  means<-sds<-setNames(vector('list',2),c('RSS','IW'))
  for(m in names(means)) {
    means[[m]]<-sapply(seq_along(sizes),function(i) finite_mean(d$n_cs[paired[,i],i,m]))
    sds[[m]]<-sapply(seq_along(sizes),function(i) finite_sd(d$n_cs[paired[,i],i,m]))
  }
  line_panel(means,'Mean CS count (+/- SD)',paste(d$locus,'| CS'),sds)
  legend('topleft',c('SuSiE-RSS','SuSiE-IW'),col=c(method_color('RSS'),method_color('IW')),
         pch=21,pt.bg='white',lty=1,bty='n',cex=.8)
  for(m in names(means)) {
    means[[m]]<-sapply(sizes,function(n) {
      if(is.null(s$distance)) return(NA_real_)
      finite_mean(s$distance$rmse_to_insample_RSS[s$distance$method==m & s$distance$n_reference==as.integer(n)])
    })
  }
  line_panel(means,'Mean RMSE to in-sample RSS','PIP agreement')
  for(m in names(means)) means[[m]]<-s$summary$sum_sample_variance[s$summary$method==m]
  line_panel(means,'Sum of per-SNP sample variances','PIP variability')
}
