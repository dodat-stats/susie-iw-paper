read_locus <- function(root,locus) {
  folder <- file.path(root,'plot_data',locus)
  list(meta=jsonlite::fromJSON(file.path(folder,'metadata.json')),
       variants=read.delim(file.path(folder,'variants.tsv')),
       pips=read.delim(gzfile(file.path(folder,'pips.tsv.gz')),check.names=FALSE),
       cs=read.delim(gzfile(file.path(folder,'credible_sets.tsv.gz'))))
}
plot_locus <- function(d,replication=1L) {
  stopifnot(replication %in% seq_len(d$meta$replications))
  old <- par(mfrow=c(3,4),mar=c(4.2,4.2,2.8,.8),mgp=c(2.4,.7,0));on.exit(par(old))
  for(method in c('RSS','IW','RSparsePro')) for(n in c(0,5000,1500,500)) {
    rep <- if(n==0)0 else replication;name <- sprintf('rep%03d_n%d_%s',rep,n,method)
    if(!name %in% names(d$pips)) {plot.new();title(paste(method,'missing fit'));next}
    y <- d$pips[[name]];x <- seq_along(y)
    size <- if(n==0)d$meta$N else n
    cs <- d$cs[d$cs$method==method & d$cs$replication==rep & d$cs$n_reference==size,,drop=FALSE]
    plot(x,y,pch=16,cex=.4,col='grey30',ylim=c(0,1),xlab='Variant index',ylab='PIP',
         main=paste(method,if(n==0)'in-sample' else format(n,big.mark=','),'|',length(unique(cs$CS)),'CS'))
    colors <- grDevices::hcl.colors(max(1,length(unique(cs$CS))),'Dark 3')
    for(i in seq_along(unique(cs$CS))) {
      a <- cs[cs$CS==unique(cs$CS)[i],];j <- match(a$variant_id,d$variants$variant_id)
      points(j,y[j],pch=1,cex=1.1,lwd=1.3,col=colors[i])
    }
  }
}
