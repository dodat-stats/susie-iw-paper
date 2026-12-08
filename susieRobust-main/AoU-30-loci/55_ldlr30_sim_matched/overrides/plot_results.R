# Plot saved aggregate results. No fitting, genotype access or LD is needed.
method_names <- c(RSS='SuSiE-RSS', IW='SuSiE-IW', RSparsePro='RSparsePro')
method_colors <- c(RSS='#D55E00', IW='#0072B2', RSparsePro='#009E73')
methods <- names(method_names)
sizes <- c(5000L,1500L,500L)
cs_palette <- function(n) rep(c('dodgerblue2','green4','#6A3D9A','#FF7F00','gold1',
  'skyblue2','#FB9A99','palegreen2','#CAB2D6','#FDBF6F','gray70','khaki2','maroon',
  'orchid1','deeppink1','blue1','steelblue4','darkturquoise','green1','yellow4',
  'yellow3','darkorange4','brown'),length.out=n)
annotations <- data.frame(letter=c('A','B','C','D'),
  rsid=c('rs6511720','rs72658867','rs2738464','rs10422256'),
  variant_id=c('chr19:11091630:G:T','chr19:11120527:G:A',
               'chr19:11131631:G:C','chr19:11105941:G:A'))

read_locus <- function(root,locus='LDLR_SMARCA4_LDL') {
  folder <- file.path(root,'plot_data',locus)
  d <- list(meta=jsonlite::fromJSON(file.path(folder,'metadata.json')),
    variants=read.delim(file.path(folder,'variants.tsv')),
    associations=read.delim(file.path(folder,'associations.tsv')),
    pips=read.delim(gzfile(file.path(folder,'pips.tsv.gz')),check.names=FALSE),
    cs=read.delim(gzfile(file.path(folder,'credible_sets.tsv.gz'))),
    summary=read.delim(file.path(root,'fit_summary.tsv')))
  d$summary <- d$summary[d$summary$locus==locus,,drop=FALSE]
  stopifnot(identical(d$variants$variant_id,d$pips$variant_id),
            identical(d$variants$variant_id,d$associations$variant_id),
            !anyDuplicated(d$pips$variant_id))
  d
}
pip_vector <- function(d,method,n=0L,replication=1L) {
  name <- sprintf('rep%03d_n%d_%s',if(n==0)0L else replication,n,method)
  if(!name %in% names(d$pips))stop('Fit not available: ',name)
  d$pips[[name]]
}
add_pointers <- function(d,y,details=FALSE) {
  j <- match(annotations$variant_id,d$variants$variant_id)
  ok <- !is.na(j);ok[ok] <- is.finite(y[j[ok]])
  if(!any(ok))return(invisible(NULL))
  j <- j[ok];a <- annotations[ok,]
  usr <- par('usr');span <- usr[2]-usr[1]
  left <- a$letter %in% c('A','B')
  tx <- ifelse(left,usr[1]+.35*span,usr[1]+.76*span)
  # Separate labels even when the four variants are near each other.
  ty <- usr[3]+c(A=.87,B=.64,C=.87,D=.64)[a$letter]*(usr[4]-usr[3])
  segments(tx,ty,j,y[j],col='grey45',lwd=.7)
  points(j,y[j],pch=16,col='#C62828',cex=.65)
  text(tx,ty,if(details)paste(a$letter,a$rsid) else a$letter,
       pos=ifelse(left,2,4),cex=.63,xpd=FALSE)
  rug(j,col='#C62828',ticksize=.025)
}
pip_panel <- function(d,method,n,replication,pointers=TRUE,details=FALSE,title=NULL) {
  y <- pip_vector(d,method,n,replication)
  b <- if(n==0)0L else replication
  z <- d$cs[d$cs$method==method & d$cs$replication==b &
              d$cs$n_reference==if(n==0)d$meta$N else n,,drop=FALSE]
  sets <- unique(as.character(z$CS));cols <- cs_palette(length(sets))
  if(is.null(title)) title <- paste(method_names[method],
     if(n==0)'| in-sample' else paste('| n =',format(n,big.mark=',',trim=TRUE)),
     '|',length(sets),'CS')
  plot(seq_along(y),y,type='n',ylim=c(0,1.02),xlab='Variant index',ylab='PIP',main=title,las=1)
  grid(col='grey90',lty=3);points(seq_along(y),y,pch=16,cex=.35,col='#222222')
  for(i in seq_along(sets)) {
    j <- match(z$variant_id[z$CS==sets[i]],d$variants$variant_id)
    stopifnot(!anyNA(j))
    points(j,y[j],pch=1,cex=1.5,lwd=2.5,col=cols[i])
  }
  if(pointers)add_pointers(d,y,details)
}
plot_locus <- function(d,replication=1L,pointers=TRUE) {
  stopifnot(replication %in% seq_len(d$meta$replications))
  old <- par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(4,3),mar=c(3.4,3.8,2.6,.8),mgp=c(2.2,.7,0),cex.main=.83,cex.axis=.85)
  # Baselines first; each reference row compares three methods on the SAME panel.
  for(n in c(0,sizes))for(m in methods)
    pip_panel(d,m,n,replication,pointers,details=n==0 && m=='RSS')
}
plot_association <- function(d) {
  y <- d$associations$neg_log10_p
  if(!any(is.finite(y)))stop('Saved marginal association probabilities are unavailable.')
  plot(seq_along(y),y,pch=16,cex=.45,xlab='Variant index',ylab=expression(-log[10](p)),
       main='LDLR-SMARCA4 | full-cohort marginal association')
  add_pointers(d,y,details=TRUE)
}
stability_data <- function(d) {
  # A fixed intersection across all methods, sizes, draws AND all baselines.
  keys <- unlist(lapply(methods,function(m)c(sprintf('rep000_n0_%s',m),
    unlist(lapply(sizes,function(n)sprintf('rep%03d_n%d_%s',seq_len(d$meta$replications),n,m))))))
  if(!all(keys %in% names(d$pips)))stop('Wait for every fit before computing the thirty-draw summaries.')
  P <- as.matrix(d$pips[,keys,drop=FALSE]);common <- rowSums(is.finite(P))==ncol(P)
  if(!any(common))stop('No common SNPs.')
  rows <- list();k <- 0L
  for(m in methods)for(n in sizes) {
    mat <- as.matrix(d$pips[common,sprintf('rep%03d_n%d_%s',seq_len(d$meta$replications),n,m),drop=FALSE])
    baseline <- pip_vector(d,'RSS',0)[common]
    own <- pip_vector(d,m,0)[common]
    variance <- apply(mat,1,var)
    for(b in seq_len(ncol(mat))) {
      k <- k+1L
      rows[[k]] <- data.frame(method=m,n_reference=n,replication=b,p_common=sum(common),
        variance_sum=sum(variance),variance_mean=mean(variance),
        rmse_rss=sqrt(mean((mat[,b]-baseline)^2)),rmse_own=sqrt(mean((mat[,b]-own)^2)))
    }
  }
  message(sum(common),'/',nrow(P),' common SNPs; ',d$meta$replications,
          ' draws; variance denominator ',d$meta$replications-1L,'.')
  do.call(rbind,rows)
}
mean_panel <- function(tab,column,title,ylab,which_methods=methods,log_y=FALSE,error_bars=TRUE) {
  values <- lapply(which_methods,function(m)lapply(sizes,function(n)
    tab[tab$method==m & tab$n_reference==n,column]))
  mu <- lapply(values,function(x)vapply(x,function(v)mean(v[is.finite(v)]),numeric(1)))
  sdv <- lapply(values,function(x)vapply(x,function(v) {
    v<-v[is.finite(v)];if(length(v)>1)sd(v) else 0
  },numeric(1)))
  lo <- Map(function(a,b)if(error_bars)a-b else a,mu,sdv)
  hi <- Map(function(a,b)if(error_bars)a+b else a,mu,sdv)
  if(log_y)for(i in seq_along(lo))lo[[i]]<-pmax(lo[[i]],mu[[i]]/100)
  yr <- range(c(unlist(lo),unlist(hi)),finite=TRUE)
  if(!all(is.finite(yr))){plot.new();title(main=title);return(invisible(NULL))}
  if(!log_y)yr[1]<-min(0,yr[1])
  if(diff(yr)==0)yr<-yr+c(-.05,.05)*max(1,abs(yr[1]))
  plot(1:3,rep(NA_real_,3),type='n',xlim=c(.85,3.15),ylim=yr,log=if(log_y)'y' else '',
       xaxt='n',xlab='Reference sample size',ylab=ylab,main=title,las=1)
  axis(1,1:3,format(sizes,big.mark=',',trim=TRUE));grid(NA,NULL,col='grey90')
  for(i in seq_along(which_methods)) {
    m<-which_methods[i];color<-method_colors[m]
    x<-1:3+if(length(which_methods)>1)(i-(length(which_methods)+1)/2)*.035 else 0
    lines(x,mu[[i]],col=color,lwd=1.8)
    if(error_bars) {
      segments(x,lo[[i]],x,hi[[i]],col=color)
      segments(x-.035,lo[[i]],x+.035,lo[[i]],col=color)
      segments(x-.035,hi[[i]],x+.035,hi[[i]],col=color)
    }
    points(x,mu[[i]],pch=21,bg='white',col=color,lwd=1.8,cex=1.1)
  }
}
plot_summaries <- function(d,baseline=c('rss','own')) {
  baseline<-match.arg(baseline);a<-stability_data(d)
  tab<-d$summary[d$summary$replication>0 & d$summary$status %in% c('converged','nonconverged'),]
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(2,3),mar=c(4,4.5,2.5,.8),oma=c(4,0,0,0),mgp=c(2.6,.7,0),cex.main=.9)
  mean_panel(tab,'n_cs','Number of credible sets','Mean CS count')
  mean_panel(tab,'eta0',expression(eta[0]),expression(eta[0]),'IW',log_y=TRUE)
  mean_panel(tab,'lambda',expression(lambda),expression(lambda),'IW',log_y=TRUE)
  # Boxplots without pairing lines; one shared legend below the full figure.
  metric<-paste0('rmse_',baseline)
  ylim<-range(c(0,a[[metric]]),finite=TRUE)
  plot(NA,xlim=c(.5,3.5),ylim=ylim,xaxt='n',xlab='Reference sample size',ylab='PIP RMSE',
       main=if(baseline=='rss')'RMSE to in-sample RSS' else 'RMSE to own in-sample fit',las=1)
  axis(1,1:3,format(sizes,big.mark=',',trim=TRUE))
  for(i in seq_along(methods))for(k in seq_along(sizes)) {
    m<-methods[i];y<-a[a$method==m & a$n_reference==sizes[k],metric]
    at<-k+(i-2)*.2;color<-method_colors[m]
    boxplot(y,at=at,add=TRUE,axes=FALSE,boxwex=.16,outline=FALSE,
            col=adjustcolor(color,.15),border=color)
    # Deterministic horizontal offsets: choosing a preview does not change RNG state.
    points(at+seq(-.045,.045,length.out=length(y)),y,pch=16,cex=.4,col=adjustcolor(color,.5))
  }
  mean_panel(a,'variance_sum','PIP variability','Sum of per-SNP variances',error_bars=FALSE)
  tab$fallback_numeric <- as.numeric(as.character(tab$fallback) %in% c('True','TRUE','1'))
  mean_panel(tab,'fallback_numeric','Single-effect fallback','Fraction of fits',
             which_methods=c('IW','RSparsePro'),error_bars=FALSE)
  par(oma=rep(0,4),fig=c(0,1,0,.06),new=TRUE,mar=rep(0,4));plot.new()
  legend('center',method_names,col=method_colors,pch=21,pt.bg='white',pt.lwd=1.8,lty=1,
         horiz=TRUE,bty='n',cex=1)
  invisible(a)
}
