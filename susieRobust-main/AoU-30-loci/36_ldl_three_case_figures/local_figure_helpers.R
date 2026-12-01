# Local plotting from minimized case-study exports; no baseline equality assumption.
# Base R only: no model fits, LD matrices, packages, or network access needed.

canonical_sets <- function(tab,method) {
  z<-tab[tab$method==method,,drop=FALSE]
  unname(sort(vapply(split(as.character(z$variant_id),as.character(z$CS)),
    function(x) paste(sort(unique(x)),collapse=';'),character(1))))
}

load_local_case <- function(path,distance_baseline=c('RSS','own'),require_all_30=TRUE) {
  distance_baseline<-match.arg(distance_baseline)
  path<-normalizePath(path,mustWork=TRUE);root<-dirname(path)
  payload<-readRDS(path)
  if(!identical(payload$format,'aou_pip_plot_data_v1')) stop('Unexpected plotting-export format')
  d<-payload$d;bcs<-payload$baseline_cs;locus<-d$locus;paths<-c(plot_data=path)
  required<-c('panel','method','CS','variant_id')
  if(!all(required %in% names(bcs))) stop('Unexpected baseline_cs.tsv columns')
  bcs<-bcs[bcs$panel=='in_sample_adjusted' & bcs$method %in% c('RSS','IW'),,drop=FALSE]
  ids<-as.character(d$variants$variant_id);sizes<-c('5000','1500','500');methods<-c('RSS','IW')
  if(!identical(d$locus,locus)||anyDuplicated(ids)||!identical(dimnames(d$pip)[[1]],ids)) stop('Locus or variant ordering differs')
  if(!identical(dimnames(d$pip)[[2]],as.character(1:30))||!all(sizes %in% dimnames(d$pip)[[3]])) stop('Expected the 30-replication, three-size experiment')
  if(!identical(rownames(d$baseline_pip),ids)||!all(methods %in% colnames(d$baseline_pip))) stop('Baseline variant ordering differs')
  if(!all(bcs$variant_id %in% ids)) stop('Unknown variant in baseline credible sets')
  if(!all(c('RSS','IW') %in% bcs$method)) stop('Both in-sample CS tables are needed for the baseline agreement check')
  statuses<-d$status[,sizes,methods,drop=FALSE]
  if(!identical(dimnames(statuses)[[1]],as.character(1:30))) stop('Unexpected status-array replication ordering')
  good<-apply(!is.na(statuses)&statuses=='converged',1,all)
  if(require_all_30&&!all(good)) stop('Some fits did not converge. Inspect d$fit_summary; explicitly set require_all_30=FALSE to use common converged replications.')
  reps<-which(good);B<-length(reps);p<-length(ids)
  if(B<2L) stop('Fewer than two common converged replications')
  fs<-d$fit_summary[d$fit_summary$replication %in% reps & d$fit_summary$n_reference %in% as.integer(sizes) & d$fit_summary$method %in% methods,,drop=FALSE]
  if(nrow(fs)!=B*6L||anyDuplicated(fs[c('replication','n_reference','method')])) stop('Incomplete or duplicated fit summary')
  if('L_max_requested' %in% names(fs) && any(!is.finite(fs$L_max_requested)|fs$L_max_requested!=10)) stop('This figure expects the experiment with Lmax=10')
  if('sample_sha256' %in% names(fs)) for(r in reps) for(n in sizes) {
    hashes<-fs$sample_sha256[fs$replication==r & fs$n_reference==as.integer(n)]
    if(length(unique(hashes[!is.na(hashes)&nzchar(hashes)]))>1L) stop('Methods have different reference sample hashes')
  }
  baseline<-d$baseline_pip[,methods,drop=FALSE]
  if(distance_baseline=='RSS') baseline[,'IW']<-baseline[,'RSS']
  if(any(colSums(is.finite(baseline))==0)) stop('Required in-sample PIPs are missing')
  if(any(baseline[is.finite(baseline)]<0|baseline[is.finite(baseline)]>1)) stop('Invalid baseline PIP value')
  keep<-rowSums(is.finite(baseline))==2L
  for(n in sizes) for(m in methods) {
    x<-matrix(d$pip[,reps,n,m],p,B)
    if(any(x[is.finite(x)]<0 | x[is.finite(x)]>1)) stop('Invalid PIP value')
    keep<-keep & rowSums(is.finite(x))==B
  }
  if(!any(keep)) stop('No common complete SNPs')
  rss_ids<-unique(as.character(bcs$variant_id[bcs$method=='RSS']))
  hits<-sort(match(rss_ids,ids))
  summary_rows<-distance_rows<-variance_rows<-list()
  for(n in sizes) for(m in methods) {
    x<-matrix(d$pip[keep,reps,n,m],sum(keep),B)
    mu<-rowMeans(x);v<-rowSums(sweep(x,1,mu,'-')^2)/(B-1L)
    reference<-baseline[keep,m]
    delta<-sweep(x,1,reference,'-');squared<-colSums(delta^2)
    stopifnot(isTRUE(all.equal(mean(squared),(B-1)/B*sum(v)+sum((mu-reference)^2),tolerance=1e-10)))
    summary_rows[[length(summary_rows)+1L]]<-data.frame(n_reference=as.integer(n),method=m,
      n_replications=B,n_variants=sum(keep),variance_denominator=B-1L,
      mean_n_cs=mean(d$n_cs[reps,n,m]),
      vector_variance=sum(v),mean_snp_variance=mean(v),mean_rmse=mean(sqrt(squared/sum(keep))),
      median_rmse=median(sqrt(squared/sum(keep))),baseline=distance_baseline)
    distance_rows[[length(distance_rows)+1L]]<-data.frame(n_reference=as.integer(n),method=m,
      replication=reps,rmse=sqrt(squared/sum(keep)),l2=sqrt(squared))
    variance_rows[[length(variance_rows)+1L]]<-data.frame(n_reference=as.integer(n),method=m,
      variant_id=ids[keep],mean_pip=mu,sample_variance=v)
  }
  finite<-is.finite(d$baseline_pip[,'RSS'])&is.finite(d$baseline_pip[,'IW'])
  agreement<-data.frame(locus=locus,
    rss_cs=length(canonical_sets(bcs,'RSS')),iw_cs=length(canonical_sets(bcs,'IW')),
    same_cs_membership=identical(canonical_sets(bcs,'RSS'),canonical_sets(bcs,'IW')),
    n_pip_pairs=sum(finite),max_abs_pip_difference=if(any(finite)) max(abs(d$baseline_pip[finite,'RSS']-d$baseline_pip[finite,'IW'])) else NA_real_,
    rmse_pip_difference=if(any(finite)) sqrt(mean((d$baseline_pip[finite,'RSS']-d$baseline_pip[finite,'IW'])^2)) else NA_real_)
  plan<-payload$sample_plan
  if(!is.null(plan)) {
    if(!all(c('replication','master_seed') %in% names(plan))||anyDuplicated(plan$replication))
      stop('Unexpected sampling metadata')
    plan$seed_sequence<-paste(plan$master_seed,plan$replication,sep=',')
  }
  hit_table<-data.frame(variant_id=ids[hits],variant_index=hits,
    RSS_PIP=d$baseline_pip[hits,'RSS'],IW_PIP=d$baseline_pip[hits,'IW'],used_in_metrics=keep[hits])
  # rs5112 and rs35136575: NCBI RefSNP GRCh38.p14 placement and C>G
  # allele verified 2026-11-07; archived records: output/pdf/apoe_rsid_update/.
  verified_names<-c('chr19:44908684:T:C'='rs429358','chr19:44908822:C:T'='rs7412',
                    'chr19:44927023:C:G'='rs5112','chr19:44935906:C:G'='rs35136575')
  snp_names<-unname(verified_names[hit_table$variant_id])
  snp_names[is.na(snp_names)]<-hit_table$variant_id[is.na(snp_names)]
  annotations<-data.frame(number=seq_along(hits),variant_id=ids[hits],variant_index=hits,
    label=snp_names,side=ifelse(seq_along(hits)<=ceiling(length(hits)/2),'left','right'))
  # Historical ordering: the Benner trio first, then rs5112. Coordinates,
  # PIPs and CS membership stay in their original genomic order.
  if(identical(sort(snp_names),sort(unname(verified_names)))) {
    pointer_order<-c('rs429358','rs7412','rs35136575','rs5112')
    annotations<-annotations[match(pointer_order,annotations$label),,drop=FALSE]
    annotations$number<-seq_len(nrow(annotations))
    rownames(annotations)<-NULL
  }
  result<-list(d=d,locus=locus,root=root,sizes=sizes,methods=methods,reps=reps,B=B,p=p,J=sum(keep),
    keep=keep,hits=hits,hit_table=hit_table,baseline_cs=bcs,agreement=agreement,
    baseline=distance_baseline,summary=do.call(rbind,summary_rows),
    distances=do.call(rbind,distance_rows),variances=do.call(rbind,variance_rows),
    sample_plan=plan,input_md5=tools::md5sum(paths),annotations=annotations,
    saved_settings=payload$settings)
  message(sprintf('%s: %d/%d common SNPs; %d/30 paired replications; variance denominator %d; RMSE baseline=%s.',
    locus,result$J,p,B,B-1L,distance_baseline))
  result
}

# Arithmetic means and sample SDs on the original scale; no endpoint clipping.
case_interval_summary <- function(case) {
  rows<-list()
  for(metric in c('n_cs','eta0','lambda')) for(m in if(metric=='n_cs') case$methods else 'IW') {
    for(n in case$sizes) {
      values<-as.numeric(case$d[[metric]][case$reps,n,m])
      if(any(!is.finite(values))) stop('Missing ',metric,' estimate in the common converged set')
      if(metric!='n_cs'&&any(values<=0)) stop('Nonpositive ',metric,' estimate')
      mu<-mean(values);spread<-sd(values)
      rows[[length(rows)+1L]]<-data.frame(metric=metric,method=m,n_reference=as.integer(n),
        n_replications=length(values),mean=mu,sd=spread,lower=mu-spread,upper=mu+spread,
        interval='mean +/- 1 sample SD',y_scale='linear')
    }
  }
  tab<-do.call(rbind,rows)
  for(metric in c('eta0','lambda')) {
    j<-tab$metric==metric
    if(all(tab$lower[j]>0)) tab$y_scale[j]<-'log10' else
      message(metric,': a mean - SD endpoint is nonpositive; using a linear axis to show the complete error bars.')
  }
  tab
}

make_preview <- function(case,replication=1L,width=16,height=14,pointsize=12,
                         show_cs_legend=FALSE,x_axis=c('index','position'),
                         variance_scale=c('sum','mean'),connect_replications=FALSE,
                         label_prefix='',pointer_panels=c(paste0('A',1:3),paste0('B',1:3),'C1'),
                         full_label_panel='A1') {
  x_axis<-match.arg(x_axis);variance_scale<-match.arg(variance_scale)
  if(length(replication)!=1L||!is.finite(replication)||replication!=as.integer(replication)||!replication %in% 1:30)
    stop('Choose an existing replication from 1 to 30')
  if(!replication %in% case$reps) stop('This replication is not in the common converged set; inspect its fit statuses')
  if(width<12||height<10||pointsize<8) stop('Use at least width=12, height=10, pointsize=8 for 12 readable panels')
  if(!all(pointer_panels %in% c('C1',paste0('A',1:3),paste0('B',1:3)))) stop('Pointers require a PIP panel')
  if(length(pointer_panels) && (length(full_label_panel)!=1L||!full_label_panel %in% pointer_panels))
    stop('Choose a full_label_panel that is included in pointer_panels')
  seed<-if(!is.null(case$sample_plan)) case$sample_plan[case$sample_plan$replication==replication,,drop=FALSE] else NULL
  if(!is.null(seed)&&nrow(seed)!=1L) stop('Selected replication is missing from sample_plan.tsv')
  fit_rows<-case$d$fit_summary
  fit_rows<-fit_rows[fit_rows$replication==replication & fit_rows$n_reference %in% as.integer(case$sizes) & fit_rows$method %in% case$methods,,drop=FALSE]
  if(nrow(fit_rows)!=6L||anyDuplicated(fit_rows[c('n_reference','method')])) stop('Expected six selected fit-summary rows')
  if('sample_sha256' %in% names(fit_rows)) for(n in case$sizes) {
    hashes<-fit_rows$sample_sha256[fit_rows$n_reference==as.integer(n)]
    if(length(unique(hashes[!is.na(hashes)&nzchar(hashes)]))>1L) stop('Methods have different reference sample hashes')
  }
  selected_hits<-do.call(rbind,lapply(case$sizes,function(n) do.call(rbind,lapply(case$methods,function(m)
    data.frame(n_reference=as.integer(n),method=m,variant_id=case$hit_table$variant_id,
      PIP=case$d$pip[case$hits,as.character(replication),n,m])))))
  pointer_targets<-do.call(rbind,lapply(pointer_panels,function(panel) {
    a<-case$annotations
    if(panel=='C1') {
      a$PIP<-case$d$baseline_pip[a$variant_index,'RSS'];a$n_reference<-NA_integer_;a$method<-'RSS'
    } else {
      n<-case$sizes[as.integer(substr(panel,2,2))];m<-if(substr(panel,1,1)=='A') 'RSS' else 'IW'
      a$PIP<-case$d$pip[a$variant_index,as.character(replication),n,m]
      a$n_reference<-as.integer(n);a$method<-m
    }
    a$panel<-panel;a$replication<-if(panel=='C1') NA_integer_ else as.integer(replication)
    a
  }))
  list(case=case,replication=as.integer(replication),width=width,height=height,pointsize=pointsize,
    show_cs_legend=show_cs_legend,x_axis=x_axis,variance_scale=variance_scale,
    connect_replications=connect_replications,label_prefix=label_prefix,
    seed=seed,selected_fits=fit_rows,selected_hits=selected_hits,
    interval_summary=case_interval_summary(case),pointer_panels=pointer_panels,full_label_panel=full_label_panel,
    pointer_targets=pointer_targets)
}

case_colors<-c(RSS='#D55E00',IW='#0072B2',reference='#C62828')
case_method_names<-c(RSS='SuSiE-RSS',IW='SuSiE-IW')

# Match the manuscript: orange filled squares and blue open circles.
case_method_points <- function(x,y,method,cex=.95,lwd=.9,alpha=1) {
  stopifnot(method %in% c('RSS','IW','RSparsePro'))
  color<-adjustcolor(case_colors[method],alpha.f=alpha)
  if(method=='IW') {
    points(x,y,pch=21,bg='white',col=color,lwd=lwd,cex=cex)
  } else {
    points(x,y,pch=if(method=='RSS')22 else 23,bg=color,col=color,lwd=lwd,cex=cex)
  }
}

panel_title <- function(id,title) {
  mtext(paste(id,title),side=3,line=.65,adj=0,font=2,cex=.97)
}

case_snp_pointers <- function(view,id,x,pip) {
  if(!id %in% view$pointer_panels) return(invisible(NULL))
  full_label_panel<-if(is.null(view$full_label_panel)) 'C1' else view$full_label_panel
  a<-view$case$annotations;a$target_x<-x[a$variant_index];a$target_pip<-pip[a$variant_index]
  a<-a[is.finite(a$target_pip),,drop=FALSE]
  xr<-range(x);span<-diff(xr)
  for(side in c('left','right')) {
    z<-a[a$side==side,,drop=FALSE]
    if(!nrow(z)) next
    # Sort labels by the plotted PIPs, with stable numbering for effectively tied heights.
    z<-z[order(-round(z$target_pip,4),z$number),,drop=FALSE]
    ly<-pmin(.85,pmax(.15,z$target_pip))
    if(length(ly)>1L) {
      gap<-if(id==full_label_panel && par('ps')>=15) .30 else .18
      for(k in 2:length(ly)) ly[k]<-min(ly[k],ly[k-1]-gap)
      if(min(ly)<.15) ly<-ly+(.15-min(ly))
    }
    left_anchor<-if(is.null(view$case$pointer_anchor_left)) .43 else view$case$pointer_anchor_left
    anchor<-xr[1]+span*if(side=='left') left_anchor else .67
    label_x<-anchor+span*if(side=='left') -.015 else .015
    labels<-if(id==full_label_panel) paste0(z$number,': ',z$label) else as.character(z$number)
    if(id==full_label_panel && par('ps')>=15)
      labels<-sub('^(.*chr[0-9XY]+):','\\1:\n',labels)
    text_cex<-if(id==full_label_panel) .70 else .82
    # A neutral leader line terminates at the SNP's exact (x, PIP) coordinates.
    segments(z$target_x,z$target_pip,anchor,ly,col='grey25',lwd=.7)
    text(label_x,ly,labels,adj=if(side=='left')1 else 0,cex=text_cex,
      font=if(id==full_label_panel)1 else 2,col='grey10')
  }
  # Redraw endpoints so leader lines do not obscure the reference SNP markers.
  points(a$target_x,a$target_pip,pch=16,cex=.6,col=case_colors['reference'])
  invisible(a)
}

case_pip_panel <- function(view,id,method='RSS',n=NULL,insample=FALSE,show_x=TRUE) {
  c<-view$case;d<-c$d
  x<-if(view$x_axis=='index') seq_len(c$p) else d$variants$position/1e6
  xlab<-if(view$x_axis=='index') 'Variant index' else 'GRCh38 position (Mb)'
  if(insample) {
    pip<-d$baseline_pip[,method];cs<-c$baseline_cs[c$baseline_cs$method==method,,drop=FALSE]
    title<-paste('In-sample',case_method_names[method])
  } else {
    pip<-d$pip[,as.character(view$replication),n,method]
    cs<-d$cs_members[d$cs_members$replication==view$replication & d$cs_members$n_reference==as.integer(n) & d$cs_members$method==method,,drop=FALSE]
    title<-sprintf('%s | n = %s',case_method_names[method],format(as.integer(n),big.mark=',',trim=TRUE))
  }
  names_cs<-unique(as.character(cs$CS));cols<-hcl.colors(max(3L,length(names_cs)),'Dark 3')
  plot(x,pip,type='n',ylim=c(0,1.02),xlab=if(show_x)xlab else '',xaxt=if(show_x)'s' else 'n',ylab='PIP',las=1,main='')
  grid(col='grey89',lty=3);points(x,pip,pch=16,cex=.36,col='#222222')
  for(i in seq_along(names_cs)) {
    j<-match(unique(cs$variant_id[cs$CS==names_cs[i]]),d$variants$variant_id)
    if(anyNA(j)) stop('Unknown plotted CS variant')
    points(x[j],pip[j],pch=1,cex=1.12,lwd=1.5,col=cols[i])
  }
  present<-is.finite(pip[c$hits]);j<-c$hits[present]
  points(x[j],pip[j],pch=16,cex=.6,col=case_colors['reference'])
  if(length(j)) rug(x[j],col=adjustcolor(case_colors['reference'],.65),ticksize=.025)
  if(view$show_cs_legend&&length(names_cs)) {
    labels<-vapply(names_cs,function(name) sprintf('%s (%d)',name,length(unique(cs$variant_id[cs$CS==name]))),character(1))
    legend('topright',labels,col=cols[seq_along(names_cs)],pch=1,pt.lwd=1.5,bty='n',cex=.58,ncol=if(length(names_cs)>6)2 else 1)
  }
  case_snp_pointers(view,id,x,pip)
  panel_title(id,sprintf('%s | %d CS',title,length(names_cs)))
}

case_paired_boxes <- function(view,id,metric=c('n_cs','rmse')) {
  metric<-match.arg(metric);c<-view$case;B<-c$B
  values<-list();at<-numeric();colors<-character()
  for(i in seq_along(c$sizes)) for(j in seq_along(c$methods)) {
    n<-c$sizes[i];m<-c$methods[j]
    if(metric=='n_cs') z<-c$d$n_cs[c$reps,n,m] else {
      tab<-c$distances[c$distances$n_reference==as.integer(n)&c$distances$method==m,]
      z<-tab$rmse[match(c$reps,tab$replication)]
    }
    if(any(!is.finite(z))) stop('A summary value is missing in the common converged set')
    values[[length(values)+1L]]<-as.numeric(z);at<-c(at,i+seq(-.18,.18,length.out=length(c$methods))[j]);colors<-c(colors,case_colors[m])
  }
  upper<-max(unlist(values),0)
  ylim<-if(metric=='n_cs') c(-.35,max(10,upper)+.6) else c(0,if(upper==0) 1e-6 else upper*1.1)
  if(metric=='rmse' && !is.null(view$rmse_ylim)) ylim<-view$rmse_ylim
  boxplot(values,at=at,boxwex=.50/length(c$methods),xaxt='n',outline=FALSE,xlim=c(.5,3.5),ylim=ylim,
    col=adjustcolor(colors,.18),border=colors,ylab=if(metric=='n_cs') 'Number of reported CSs' else 'PIP RMSE',
    xlab='Reference sample size',main='',las=1)
  axis(1,at=1:3,labels=format(as.integer(c$sizes),big.mark=',',trim=TRUE))
  if(metric=='n_cs') abline(h=10,lty=3,col='grey55')
  offset<-seq(-.06,.06,length.out=B)
  if(view$connect_replications) for(i in 1:3) {
    j<-2*i-1L;segments(at[j]+offset,values[[j]],at[j+1]+offset,values[[j+1]],col=adjustcolor('grey40',.13))
  }
  for(j in seq_along(values)) case_method_points(at[j]+offset,values[[j]],
    c$methods[(j-1L)%%length(c$methods)+1L],cex=.46,lwd=.65,alpha=.7)
  panel_title(id,if(metric=='n_cs') 'Number of reported CSs' else if(c$baseline=='RSS') 'RMSE to in-sample RSS PIPs' else 'RMSE to own in-sample PIPs')
}

case_mean_error_line <- function(x,tab,method) {
  color<-case_colors[method];visible<-tab$upper>tab$lower
  segments(x[visible],tab$lower[visible],x[visible],tab$upper[visible],col=color,lwd=1.4)
  for(endpoint in c('lower','upper')) segments(x[visible]-.04,tab[[endpoint]][visible],
    x[visible]+.04,tab[[endpoint]][visible],col=color,lwd=1.4)
  lines(x,tab$mean,lwd=1.8,col=color)
  case_method_points(x,tab$mean,method)
}

case_cs_mean_panel <- function(view,id) {
  c<-view$case
  tab<-view$interval_summary[view$interval_summary$metric=='n_cs',]
  lo<-min(0,tab$lower);hi<-max(1,tab$upper);span<-hi-lo
  plot(1:3,rep(0,3),type='n',xaxt='n',xlim=c(.85,3.15),ylim=c(lo,hi+.08*span),
    xlab='Reference sample size',ylab='Number of reported CSs',main='',las=1)
  axis(1,at=1:3,labels=format(as.integer(c$sizes),big.mark=',',trim=TRUE))
  grid(nx=NA,col='grey90')
  for(m in c$methods) {
    z<-tab[tab$method==m,];z<-z[match(as.integer(c$sizes),z$n_reference),]
    offset <- seq(-.025,.025,length.out=length(c$methods))[match(m,c$methods)]
    case_mean_error_line(1:3+offset,z,m)
  }
  panel_title(id,'Number of reported CSs')
}

case_parameter_panel <- function(view,id,parameter=c('eta0','lambda')) {
  parameter<-match.arg(parameter);c<-view$case
  tab<-view$interval_summary[view$interval_summary$metric==parameter,]
  tab<-tab[match(as.integer(c$sizes),tab$n_reference),]
  logarithmic<-all(tab$y_scale=='log10')
  endpoints<-c(tab$lower,tab$upper)
  if(logarithmic) {
    ranges<-range(log10(endpoints));ylim<-10^(ranges+c(-1,1)*.1*max(diff(ranges),.1))
  } else {
    ranges<-range(endpoints);ylim<-ranges+c(-1,1)*.1*max(diff(ranges),1e-8)
  }
  ylab<-if(parameter=='eta0') expression(eta[0]) else expression(lambda)
  plot(1:3,tab$mean,type='n',log=if(logarithmic)'y' else '',ylim=ylim,xlim=c(.85,3.15),xaxt='n',
    ylab=ylab,xlab='Reference sample size',main='',las=1)
  axis(1,at=1:3,labels=format(as.integer(c$sizes),big.mark=',',trim=TRUE))
  grid(nx=NA,col='grey90')
  case_mean_error_line(1:3,tab,'IW')
  panel_title(id,if(parameter=='eta0') 'SuSiE-IW | eta0' else 'SuSiE-IW | lambda')
}

case_variance_panel <- function(view,id) {
  c<-view$case;field<-if(view$variance_scale=='sum') 'vector_variance' else 'mean_snp_variance'
  top<-max(c$summary[[field]],0);if(top==0) top<-1e-6
  plot(1:3,rep(0,3),type='n',xaxt='n',ylim=c(0,1.1*top),xlab='Reference sample size',
    ylab=if(view$variance_scale=='sum') 'Sum of per-SNP PIP variances' else 'Mean per-SNP PIP variance',main='',las=1)
  axis(1,at=1:3,labels=format(as.integer(c$sizes),big.mark=',',trim=TRUE));grid(nx=NA,col='grey90')
  for(m in c$methods) {
    z<-c$summary[c$summary$method==m,];z<-z[match(as.integer(c$sizes),z$n_reference),]
    lines(1:3,z[[field]],lwd=1.8,col=case_colors[m])
    case_method_points(1:3,z[[field]],m)
  }
  panel_title(id,'PIP variability across replications')
}

draw_case_panel <- function(view,panel) {
  if(grepl('^[AB][123]$',panel)) {
    i<-as.integer(substr(panel,2,2));m<-if(substr(panel,1,1)=='A') 'RSS' else 'IW'
    case_pip_panel(view,panel,m,view$case$sizes[i])
  } else switch(panel,
    C1=case_pip_panel(view,panel,insample=TRUE),C2=case_cs_mean_panel(view,panel),
    C3=case_paired_boxes(view,panel,'rmse'),D1=case_variance_panel(view,panel),
    D2=case_parameter_panel(view,panel,'eta0'),D3=case_parameter_panel(view,panel,'lambda'),stop('Unknown panel'))
  invisible(view)
}

draw_case_figure <- function(view,row=NULL,panels=NULL) {
  if(!is.null(row)&&(length(row)!=1L||!row %in% LETTERS[1:4])) stop('Choose row A, B, C, or D')
  if(is.null(panels)) panels<-as.vector(t(outer(if(is.null(row)) LETTERS[1:4] else row,1:3,paste0)))
  if(!length(panels)||length(panels)%%3L!=0L) stop('Supply panels in complete rows of three')
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(length(panels)/3,3),mar=c(3.7,4.35,2.1,.8),oma=c(2.6,0,2.2,0),
    cex=1,cex.axis=.82,cex.lab=.9,mgp=c(2.6,.7,0),tcl=-.25)
  for(panel in panels) draw_case_panel(view,panel)
  prefix<-if(nzchar(view$label_prefix)) paste(view$label_prefix,'|') else ''
  mtext(sprintf('%s %s | reference replication %d | summary panels: %d replications',prefix,
    gsub('_',' / ',sub('_LDL$','',view$case$locus)),view$replication,view$case$B),side=3,outer=TRUE,line=.65,font=2,cex=1.05)
  footer_height<-.48/par('din')[2]
  par(fig=c(0,1,0,footer_height),mar=c(0,0,0,0),oma=c(0,0,0,0),new=TRUE,cex=1,xpd=NA)
  plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  # The shared legend uses the same colors and marker shapes as Figure 2.
  labels<-case_method_names
  if(identical(view$case$annotation_mode,'literature'))
    labels<-c(labels,reference='Literature variants')
  widths<-strwidth(unname(labels),cex=.95)+.04
  left<-(1-sum(widths)-.04*(length(labels)-1))/2
  for(m in names(labels)) {
    if(m=='reference') points(left+.0125,.5,pch=16,col=case_colors[m],cex=.8) else {
      lines(c(left,left+.025),c(.5,.5),col=case_colors[m],lwd=1.8)
      case_method_points(left+.0125,.5,m)
    }
    text(left+.04,.5,labels[m],adj=c(0,.5),cex=.95)
    left<-left+widths[match(m,names(labels))]+.04
  }
  invisible(view)
}

save_case_figure <- function(view,directory,dpi=300,overwrite=FALSE) {
  if(!is.finite(dpi)||dpi<72||dpi>600) stop('Use dpi between 72 and 600')
  names_out<-c('figure.pdf','figure.png','figure_preview.png','pointer_detail.png','figure_data.rds','summary.tsv','interval_summary.tsv','distances.tsv',
    'per_snp_variances.tsv','baseline_agreement.tsv','highlighted_variants.tsv','selected_fit_summary.tsv',
    'selected_highlight_PIPs.tsv','snp_annotations.tsv','pointer_targets.tsv','settings.txt','sessionInfo.txt')
  if(dir.exists(directory)&&!overwrite&&length(list.files(directory,all.files=TRUE,no..=TRUE)))
    stop('Output directory is not empty. Choose another export_name or explicitly set overwrite=TRUE.')
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  pdf(file.path(directory,'figure.pdf'),width=view$width,height=view$height,pointsize=view$pointsize,useDingbats=FALSE)
  tryCatch(draw_case_figure(view),finally=dev.off())
  png(file.path(directory,'figure.png'),width=view$width,height=view$height,units='in',res=dpi,pointsize=view$pointsize)
  tryCatch(draw_case_figure(view),finally=dev.off())
  png(file.path(directory,'figure_preview.png'),width=view$width,height=view$height,units='in',res=140,pointsize=view$pointsize)
  tryCatch(draw_case_figure(view),finally=dev.off())
  png(file.path(directory,'pointer_detail.png'),width=view$width,height=5.2,units='in',res=180,pointsize=view$pointsize)
  tryCatch(draw_case_figure(view,panels=c(if(length(view$pointer_panels)) view$full_label_panel else 'A1','A3','B3')),finally=dev.off())
  saveRDS(view,file.path(directory,'figure_data.rds'))
  tables<-list(summary=view$case$summary,interval_summary=view$interval_summary,
    distances=view$case$distances,per_snp_variances=view$case$variances,
    baseline_agreement=view$case$agreement,highlighted_variants=view$case$hit_table,
    selected_fit_summary=view$selected_fits,selected_highlight_PIPs=view$selected_hits,
    snp_annotations=view$case$annotations,pointer_targets=view$pointer_targets)
  for(name in names(tables)) write.table(tables[[name]],file.path(directory,paste0(name,'.tsv')),
    sep='\t',quote=TRUE,row.names=FALSE,na='NA')
  metadata<-view[setdiff(names(view),c('case','selected_fits','selected_hits','interval_summary','pointer_targets'))]
  metadata$method_colors<-case_colors[c('RSS','IW')]
  metadata$method_markers<-c(RSS='filled square',IW='white-filled blue-outline circle')
  metadata$style_reference<-'tex/figures/Figure2-combined-mismatch-v6.pdf'
  metadata$error_bars<-'C2/D2/D3: arithmetic mean +/- 1 sample SD, on the original scale'
  metadata$layout<-c(C1='In-sample RSS',C2='CS count',C3='RMSE',D1='PIP variance',D2='eta0',D3='lambda')
  metadata$input_md5<-view$case$input_md5;metadata$baseline<-view$case$baseline
  metadata$common_variant_ids<-view$case$d$variants$variant_id[view$case$keep]
  writeLines(capture.output(dput(metadata)),file.path(directory,'settings.txt'))
  writeLines(capture.output(sessionInfo()),file.path(directory,'sessionInfo.txt'))
  message('Saved the selected preview to: ',normalizePath(directory))
  invisible(file.path(directory,names_out))
}

# Display both in-sample fits; useful when their PIPs or CS counts differ.
draw_baselines <- function(view) {
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(1,2),mar=c(4,4,3,1))
  for(m in c('RSS','IW')) case_pip_panel(view,'',method=m,insample=TRUE)
  invisible(view$case$agreement)
}
