# Base-R analysis/plotting helpers. Saved reports do not require LD or model packages.
.libPaths(c(Sys.getenv('AOU_LDL_R_LIBRARY',unset=file.path(path.expand('~'),'.local','share','aou-ldl-three',paste0('R-',getRversion()),'library')),.libPaths()))
`%||%`<-function(x,y) if(is.null(x)||!length(x)) y else x
readj<-function(path) jsonlite::fromJSON(path,simplifyVector=FALSE)
method_label<-function(m) if(m=='RSS') 'SuSiE-SS (RSS)' else 'SuSiE-IW'
method_color<-function(m) if(m=='RSS') '#D55E00' else '#0072B2'
input_dir<-function(locus) {
  candidates<-c(file.path('inputs',locus),file.path('reports','data',locus),file.path('data',locus))
  found<-candidates[dir.exists(candidates)];if(!length(found)) stop('Cannot locate saved plotting data');found[1]
}
write_tsv<-function(x,path,compress=FALSE) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,'.partial');con<-if(compress) gzfile(tmp,'wt') else file(tmp,'wt')
  tryCatch(write.table(x,con,sep='\t',quote=TRUE,row.names=FALSE,na='NA'),finally=close(con))
  stopifnot(file.rename(tmp,path))
}
atomic_rds<-function(x,path) {saveRDS(x,paste0(path,'.partial'));stopifnot(file.rename(paste0(path,'.partial'),path))}

read_locus_results<-function(e,locus) {
  inp<-input_dir(locus);variants<-read.delim(file.path(inp,'variants.tsv'),check.names=FALSE)
  associations<-read.delim(file.path(inp,'associations.tsv'),check.names=FALSE);meta<-readj(file.path(inp,'meta.json'))
  stopifnot(identical(variants$variant_id,associations$variant_id))
  sizes<-as.integer(unlist(e$reference_sizes));M<-c('RSS','IW');B<-e$replications;p<-nrow(variants)
  dimensions<-list(variant_id=variants$variant_id,replication=as.character(seq_len(B)),n_reference=as.character(sizes),method=M)
  pip<-array(NA_real_,c(p,B,length(sizes),2),dimnames=dimensions)
  eligible<-array(FALSE,c(p,B,length(sizes)),dimnames=dimensions[1:3])
  status<-array('not_run',c(B,length(sizes),2),dimnames=dimensions[2:4])
  ncs<-array(NA_real_,dim(status),dimnames=dimnames(status));eta<-ncs;lambda<-ncs;niter<-ncs;niter_total<-ncs
  summary_rows<-list();members<-list()
  batch_state<-if(file.exists('batch_state.json')) readj('batch_state.json') else list()
  numeric_fields<-c('n_cs','eta0','lambda','selected_L','elapsed_seconds','ld_seconds')
  for(rep in seq_len(B)) for(ni in seq_along(sizes)) for(mi in seq_along(M)) {
    n<-sizes[ni];m<-M[mi];folder<-file.path('results',locus,sprintf('rep%03d',rep),paste0('n',n),m)
    sfile<-file.path(folder,'summary.json');s<-if(file.exists(sfile)) readj(sfile) else list()
    st<-s$status %||% 'not_run'
    worker<-batch_state$loci[[locus]][[sprintf('rep%03d_n%d_%s',rep,n,m)]]
    if(!length(s)&&!is.null(worker)) {
      if(identical(worker$status,'failed')) st<-if(identical(worker$returncode,124L)||identical(worker$returncode,124)) 'timeout' else 'worker_failed'
      s$error<-worker$detail %||% ''
    }
    if(file.exists(sfile)&&!file.exists(file.path(folder,'complete.json'))) st<-'uncommitted'
    row<-data.frame(locus=locus,replication=rep,n_reference=n,method=m,status=st,
      n_gwas=meta$n_gwas,p_full=p,p_retained=s$p_retained %||% NA_integer_,
      n_cs=s$n_cs %||% NA_integer_,eta0=s$eta0 %||% NA_real_,lambda=s$lambda %||% NA_real_,
      selected_L=s$selected_L %||% NA_integer_,L_max_requested=s$L_max_requested %||% 10L,
      tol=s$tol %||% NA_real_,convergence_criterion=s$convergence_criterion %||% '',
      n_iter=s$n_iter %||% NA_integer_,n_iter_total=s$n_iter_total %||% NA_integer_,
      n_iter_fallback=s$n_iter_fallback %||% NA_integer_,n_initializations=s$n_initializations %||% NA_integer_,
      n_failed_initializations=s$n_failed_initializations %||% NA_integer_,
      iteration_count_complete=s$iteration_count_complete %||% FALSE,
      elapsed_seconds=s$elapsed_seconds %||% NA_real_,ld_seconds=s$ld_seconds %||% NA_real_,
      sample_sha256=s$sample_sha256 %||% '',ld_sha256=s$ld_sha256 %||% '',
      error=s$error %||% '',warnings=s$warnings %||% '')
    summary_rows[[length(summary_rows)+1L]]<-row
    status[rep,ni,mi]<-st;ncs[rep,ni,mi]<-row$n_cs;eta[rep,ni,mi]<-row$eta0;lambda[rep,ni,mi]<-row$lambda
    niter[rep,ni,mi]<-row$n_iter;niter_total[rep,ni,mi]<-row$n_iter_total
    f<-file.path(folder,'pip.tsv.gz')
    if(file.exists(f)) {
      tab<-read.delim(f,check.names=FALSE)
      stopifnot(identical(tab$variant_id,variants$variant_id),all(is.na(tab$PIP)|is.finite(tab$PIP)&tab$PIP>=0&tab$PIP<=1))
      if(mi==2 && any(eligible[,rep,ni]) && !identical(unname(eligible[,rep,ni]),as.logical(tab$eligible))) stop('Method QC masks differ')
      pip[,rep,ni,mi]<-tab$PIP;eligible[,rep,ni]<-as.logical(tab$eligible)
    }
    f<-file.path(folder,'cs_members.tsv')
    if(file.exists(f)) {
      cs<-read.delim(f,check.names=FALSE)
      if(nrow(cs)) members[[length(members)+1L]]<-cbind(locus=locus,replication=rep,n_reference=n,method=m,status=st,cs)
    }
  }
  baseline<-matrix(NA_real_,p,2,dimnames=list(variants$variant_id,M))
  if(file.exists(file.path(inp,'baseline_pip.tsv'))) {
    b<-read.delim(file.path(inp,'baseline_pip.tsv'),check.names=FALSE);stopifnot(identical(b$variant_id,variants$variant_id))
    for(m in M) if(paste0('in_sample_adjusted_',m) %in% names(b)) baseline[,m]<-b[[paste0('in_sample_adjusted_',m)]]
  }
  signal<-rowSums(baseline>=.1,na.rm=TRUE)>0
  if(file.exists(file.path(inp,'baseline_cs.tsv'))) {
    baseline_cs<-read.delim(file.path(inp,'baseline_cs.tsv'),check.names=FALSE)
    signal<-signal | variants$variant_id %in% baseline_cs$variant_id
  }
  empty_cs<-data.frame(locus=character(),replication=integer(),n_reference=integer(),method=character(),status=character(),
    CS=character(),component=integer(),variant_index=integer(),variant_id=character(),position=integer(),PIP=double(),
    component_probability=double(),min_abs_corr=double())
  list(locus=locus,variants=variants,associations=associations,meta=meta,pip=pip,eligible=eligible,status=status,
       n_cs=ncs,eta0=eta,lambda=lambda,n_iter=niter,n_iter_total=niter_total,baseline_pip=baseline,baseline_signal=signal,
       fit_summary=do.call(rbind,summary_rows),cs_members=if(length(members)) do.call(rbind,members) else empty_cs)
}

row_statistics<-function(x) {
  finite<-is.finite(x);n<-rowSums(finite);z<-x;z[!finite]<-0
  mean<-rowSums(z)/n;mean[n==0]<-NA_real_
  centered<-x-mean;centered[!finite]<-0
  variance<-rowSums(centered^2)/(n-1);variance[n<2]<-NA_real_
  q<-t(vapply(seq_len(nrow(x)),function(i) {
    a<-x[i,is.finite(x[i,])];if(!length(a)) rep(NA_real_,3) else unname(quantile(a,c(.05,.5,.95)))
  },numeric(3)))
  frequency<-function(threshold) {r<-rowSums(x>=threshold,na.rm=TRUE)/n;r[n==0]<-NA_real_;r}
  data.frame(n_paired=n,mean_pip=mean,variance_pip=variance,sd_pip=sqrt(variance),q05=q[,1],median_pip=q[,2],q95=q[,3],
    frequency_pip_ge_0.1=frequency(.1),frequency_pip_ge_0.5=frequency(.5),frequency_pip_ge_0.9=frequency(.9))
}
finite_mean<-function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
finite_sd<-function(x) if(sum(is.finite(x))>1) sd(x[is.finite(x)]) else NA_real_
finite_quantile<-function(x,q) if(any(is.finite(x))) unname(quantile(x[is.finite(x)],q)) else NA_real_

stability_statistics<-function(d) {
  sizes<-dimnames(d$pip)$n_reference;M<-c('RSS','IW');B<-dim(d$pip)[2];p<-dim(d$pip)[1]
  variants<-list();loci<-list();comparisons<-list();summaries<-list()
  for(ni in seq_along(sizes)) {
    paired<-d$status[,ni,1]=='converged' & d$status[,ni,2]=='converged'
    x<-matrix(d$pip[,,ni,1],p,B);y<-matrix(d$pip[,,ni,2],p,B)
    use<-is.finite(x)&is.finite(y);use[,!paired]<-FALSE
    x[!use]<-NA_real_;y[!use]<-NA_real_
    stats<-list(RSS=row_statistics(x),IW=row_statistics(y));summaries[[sizes[ni]]]<-stats
    comparisons[[length(comparisons)+1L]]<-data.frame(locus=d$locus,n_reference=as.integer(sizes[ni]),
      variant_id=d$variants$variant_id,position=d$variants$position,n_paired=stats$RSS$n_paired,
      complete_all_pairs=stats$RSS$n_paired==B,baseline_signal=d$baseline_signal,
      mean_RSS=stats$RSS$mean_pip,mean_IW=stats$IW$mean_pip,
      variance_RSS=stats$RSS$variance_pip,variance_IW=stats$IW$variance_pip,
      delta_variance_IW_minus_RSS=stats$IW$variance_pip-stats$RSS$variance_pip,
      variance_ratio_IW_over_RSS=ifelse(stats$RSS$variance_pip>0,stats$IW$variance_pip/stats$RSS$variance_pip,NA_real_))
    for(mi in 1:2) {
      m<-M[mi];s<-stats[[m]];mat<-if(mi==1) x else y
      variants[[length(variants)+1L]]<-cbind(locus=d$locus,n_reference=as.integer(sizes[ni]),method=m,
        variant_id=d$variants$variant_id,position=d$variants$position,baseline_signal=d$baseline_signal,
        baseline_pip=d$baseline_pip[,mi],s,complete_all_pairs=s$n_paired==B)
      baseline_delta<-s$mean_pip-d$baseline_pip[,mi]
      mass<-colSums(mat[,paired,drop=FALSE],na.rm=TRUE)
      cs<-d$n_cs[paired,ni,mi]
      loci[[length(loci)+1L]]<-data.frame(locus=d$locus,n_reference=as.integer(sizes[ni]),method=m,
        expected_replications=B,converged_method=sum(d$status[,ni,mi]=='converged'),paired_converged=sum(paired),
        variants_with_ge2_pairs=sum(s$n_paired>=2),variants_with_all_pairs=sum(s$n_paired==B),
        baseline_signal_variants=sum(d$baseline_signal),
        mean_variance_all=finite_mean(s$variance_pip),
        mean_variance_complete_pairs=finite_mean(s$variance_pip[s$n_paired==B]),
        mean_variance_baseline_signal=finite_mean(s$variance_pip[d$baseline_signal]),
        mean_pip_mass=finite_mean(mass),sd_pip_mass=finite_sd(mass),
        mean_pip_baseline_signal=finite_mean(s$mean_pip[d$baseline_signal]),
        rmse_mean_pip_vs_insample=sqrt(finite_mean(baseline_delta^2)),
        rmse_mean_pip_vs_insample_signal=sqrt(finite_mean(baseline_delta[d$baseline_signal]^2)),
        mean_cs=finite_mean(cs),sd_cs=finite_sd(cs),min_cs=finite_quantile(cs,0),max_cs=finite_quantile(cs,1),
        median_eta0=finite_quantile(d$eta0[paired,ni,mi],.5),eta0_q05=finite_quantile(d$eta0[paired,ni,mi],.05),
        eta0_q95=finite_quantile(d$eta0[paired,ni,mi],.95),median_lambda=finite_quantile(d$lambda[paired,ni,mi],.5))
      last<-length(loci)
      loci[[last]]$median_n_iter<-finite_quantile(d$n_iter[paired,ni,mi],.5)
      loci[[last]]$max_n_iter<-finite_quantile(d$n_iter[paired,ni,mi],1)
      loci[[last]]$median_n_iter_total<-finite_quantile(d$n_iter_total[paired,ni,mi],.5)
      loci[[last]]$max_n_iter_total<-finite_quantile(d$n_iter_total[paired,ni,mi],1)
    }
  }
  list(variant=do.call(rbind,variants),locus=do.call(rbind,loci),comparison=do.call(rbind,comparisons),by_size=summaries)
}

association_panel<-function(d) {
  x<-d$variants$position/1e6
  plot(x,pmin(d$associations$neg_log10_p,320),pch=16,cex=.35,col='#333333',
    xlab='GRCh38 position (Mb)',ylab=expression(-log[10](P)),main=paste(d$locus,'| fixed full-cohort GWAS | N =',d$meta$n_gwas))
  abline(v=d$meta$locus$anchor/1e6,col='grey60',lty=3)
}
setup_panels<-function() {
  layout(matrix(c(1,1,1,2,3,4,5,6,7),nrow=3,byrow=TRUE),heights=c(.85,1,1))
  par(mar=c(3.4,3.6,2.8,.6),oma=c(2.4,0,.3,0),mgp=c(2.1,.6,0),tcl=-.25)
}
plot_stability<-function(d,s) {
  old<-par(no.readonly=TRUE);on.exit({layout(1);par(old)});setup_panels();association_panel(d)
  x<-d$variants$position/1e6;sizes<-dimnames(d$pip)$n_reference
  for(m in c('RSS','IW')) for(n in sizes) {
    a<-s$by_size[[n]][[m]];color<-method_color(m)
    plot(x,a$mean_pip,ylim=c(0,1),pch=16,cex=.33,col='grey75',
      xlab='GRCh38 position (Mb)',ylab='PIP',main='')
    title(paste(method_label(m),'| reference n =',n),line=1.65,cex.main=.95)
    pick<-is.finite(a$q95)&a$q95>=.02
    segments(x[pick],a$q05[pick],x[pick],a$q95[pick],col=adjustcolor(color,alpha.f=.35))
    points(x[pick],a$mean_pip[pick],pch=16,cex=.55,col=color)
    b<-d$baseline_pip[,m];j<-is.finite(b)&b>=.02;points(x[j],b[j],pch=1,cex=.8,col='#222222')
    abline(v=d$meta$locus$anchor/1e6,col='grey65',lty=3)
    ni<-match(n,sizes);pairs<-sum(d$status[,ni,1]=='converged'&d$status[,ni,2]=='converged')
    mtext(paste('Paired converged fits:',pairs,'/',dim(d$pip)[2]),side=3,line=.25,cex=.65)
  }
  mtext('Colored dots: mean PIP; bars: 5th–95th percentiles across paired fits; open circles: in-sample PIP.',side=1,outer=TRUE,line=.65,cex=.72)
  mtext('SNPs failing reference QC are NA. Subsampling ranges are not posterior credible intervals.',side=1,outer=TRUE,line=1.6,cex=.65)
}
plot_replicate<-function(d,rep) {
  stopifnot(rep>=1,rep<=dim(d$pip)[2]);old<-par(no.readonly=TRUE);on.exit({layout(1);par(old)})
  setup_panels();association_panel(d);x<-d$variants$position/1e6;sizes<-dimnames(d$pip)$n_reference
  for(mi in 1:2) for(ni in seq_along(sizes)) {
    m<-c('RSS','IW')[mi];n<-sizes[ni];values<-d$pip[,rep,ni,mi]
    plot(x,values,ylim=c(0,1),pch=16,cex=.35,col='grey75',xlab='GRCh38 position (Mb)',ylab='PIP',
      main='')
    title(paste(method_label(m),'| reference n =',n,'| CS:',d$n_cs[rep,ni,mi]),line=1.65,cex.main=.95)
    cs<-d$cs_members[d$cs_members$replication==rep & d$cs_members$n_reference==as.integer(n)&d$cs_members$method==m,,drop=FALSE]
    sets<-unique(cs$CS);colors<-hcl.colors(max(3,length(sets)),'Dark 3')
    for(i in seq_along(sets)) {j<-match(cs$variant_id[cs$CS==sets[i]],d$variants$variant_id);points(x[j],values[j],pch=16,cex=.55,col=colors[i])}
    abline(v=d$meta$locus$anchor/1e6,col='grey65',lty=3)
    label<-d$status[rep,ni,mi]
    if(m=='IW'&&is.finite(d$eta0[rep,ni,mi])) label<-paste(label,'; eta0 =',format(d$eta0[rep,ni,mi],digits=3))
    mtext(label,side=3,line=.25,cex=.65,col=if(d$status[rep,ni,mi]=='converged') 'grey30' else '#B22222')
  }
  mtext(paste('Replication',rep,'| nested samples 5,000 > 1,500 > 500 | same samples for both methods'),side=1,outer=TRUE,line=.6,cex=.72)
  mtext('Colors identify credible sets within each fit. These fits use raw reference LD.',side=1,outer=TRUE,line=1.6,cex=.65)
}
plot_variance_comparison<-function(d,s) {
  old<-par(no.readonly=TRUE);on.exit(par(old));par(mfrow=c(1,3),mar=c(4.2,4.2,3,.7),oma=c(2,0,1.2,0))
  for(n in dimnames(d$pip)$n_reference) {
    a<-s$comparison[s$comparison$n_reference==as.integer(n),];bound<-max(c(a$variance_RSS,a$variance_IW,.001),na.rm=TRUE)
    plot(a$variance_RSS,a$variance_IW,xlim=c(0,bound),ylim=c(0,bound),pch=16,cex=.5,col=adjustcolor('grey50',.45),
      xlab='Variance of RSS PIP',ylab='Variance of IW PIP',main=paste('Reference n =',n))
    j<-a$baseline_signal;points(a$variance_RSS[j],a$variance_IW[j],pch=16,cex=.6,col='#007C83');abline(0,1,lty=2,col='grey30')
  }
  mtext(d$locus,outer=TRUE,side=3,line=.2)
  mtext('Sample variance across paired converged fits. Teal: in-sample CS member or PIP >= 0.1 in either method.',outer=TRUE,side=1,line=.6,cex=.7)
}
