# Exploratory eta0 path and RSS L=3,4 fits on the same R_1500.
# Every new fit starts from the package defaults (no warm-start path dependence).
self <- tryCatch(sys.frame(1)$ofile,error=function(e) NULL)
if(is.null(self)) self <- sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(self,mustWork=TRUE))
.libPaths(c(file.path(here,'r-library'),.libPaths()))
stopifnot(as.character(packageVersion('susieRobust'))=='0.0.0.9005',
          as.character(packageVersion('susieR'))=='0.16.6')
if(requireNamespace('RhpcBLASctl',quietly=TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1)
}
source(file.path(here,'fit_support.R'))
input <- file.path(dirname(here),'APOE_figure_inputs_rep001')
source(file.path(input,'read_apoe_inputs.R'))
d <- read_apoe_panel(input,'reference_1500')
variants <- read.delim(file.path(input,'variants.tsv'),check.names=FALSE)
keep <- match(d$variants$variant_id,variants$variant_id)
baseline <- readRDS(file.path(here,'original_v1/reference_1500_IW.rds'))
rss10 <- readRDS(file.path(here,'original_v1/reference_1500_RSS.rds'))
rss_in <- readRDS(file.path(here,'original_v1/in_sample_adjusted_RSS.rds'))
stopifnot(identical(keep,baseline$retained_indices))
eta_hat <- baseline$summary$eta0
out <- file.path(here,'eta0_tuning_1500_v1')
figdir <- file.path(normalizePath(file.path(here,'../../..')),'output/pdf/apoe_local_refit/eta0_tuning_1500_v1')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(figdir,recursive=TRUE,showWarnings=FALSE)

fit_iw <- function(multiplier) susieRobust::susie_iw(
  v=d$v,R0=d$R,N=d$n_gwas,L=10L,lambda_min=1e-5,lambda_max=.2,
  lambda_fixed=NULL,eta0_fixed=multiplier*eta_hat,
  eta0_init=c(100,1000,5000,10000),eta0_bounds=c(1,1e8),
  scaled_prior_variance=.2,coverage=.95,min_abs_corr=.5,
  max_iter=2000L,tol=1e-4,optimizer_starts=3L,
  purity_matrix='R0',ser_fallback=TRUE,partition_ser=FALSE,verbose=FALSE)
fit_rss <- function(L) {
  f <- susieR::susie_ss(XtX=d$n_gwas*d$R,Xty=d$n_gwas*d$v,
    yty=d$n_gwas,n=d$n_gwas,L=L,standardize=FALSE,residual_variance=1,
    estimate_residual_variance=FALSE,scaled_prior_variance=.2,
    estimate_prior_variance=TRUE,check_prior=FALSE,coverage=NULL,
    max_iter=2000L,tol=1e-4)
  f$pip <- susieR::susie_get_pip(f)
  f$sets <- susieR::susie_get_cs(f,Xcorr=d$R,coverage=.95,min_abs_corr=.5,n_purity=ncol(d$R))
  f
}
fingerprint <- digest::digest(list(baseline=baseline$fingerprint,
  data=list(v=d$v,R=d$R,N=d$n_gwas),eta_hat=eta_hat,
  iw=body(fit_iw),rss=body(fit_rss)),algo='sha256')
records <- list()
save_summary <- function() {
  tab <- do.call(rbind,lapply(names(records),function(key) {
    r<-records[[key]];s<-r$summary
    data.frame(setting=key,method=s$method,multiplier=s$multiplier %||% NA_real_,
      L=s$L %||% 10L,status=s$status,n_cs=s$n_cs,eta0=s$eta0,lambda=s$lambda,
      n_iter=s$n_iter,ser_fallback=isTRUE(r$fit$diagnostics$fallback$used),
      elapsed_seconds=s$elapsed_seconds,warnings=s$warnings)
  }))
  write.table(tab,file.path(out,'tuning_path.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
  tab
}
run_fit <- function(method,value) {
  key <- if(method=='IW') paste0('IW_eta_',format(value,scientific=FALSE,trim=TRUE),'x') else paste0('RSS_L',value)
  if(key %in% names(records)) return(records[[key]])
  path <- file.path(out,paste0(key,'.rds'))
  if(file.exists(path)) {
    r <- readRDS(path);stopifnot(identical(r$fingerprint,fingerprint))
  } else {
    cat(format(Sys.time()),'START',key,'\n');flush.console()
    set.seed(20261106L);start <- proc.time()[3];warnings <- character()
    f <- withCallingHandlers(if(method=='IW') fit_iw(value) else fit_rss(value),
      warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
    if(method=='IW') stopifnot(isTRUE(all.equal(f$eta0,value*eta_hat)),
                              identical(f$eta0_estimated,FALSE),isTRUE(f$lambda_estimated))
    stopifnot(length(f$pip)==length(keep),all(is.finite(f$pip)),all(f$pip>=0 & f$pip<=1))
    pip <- rep(NA_real_,nrow(variants));pip[keep]<-f$pip
    s <- c(list(method=method,multiplier=if(method=='IW') value else NA_real_,
      L=if(method=='IW') 10L else value,status=if(isTRUE(f$converged)) 'converged' else 'nonconverged',
      n_cs=length(f$sets[['cs']]),eta0=f$eta0 %||% NA_real_,lambda=f$selected_lambda %||% NA_real_,
      elapsed_seconds=unname(proc.time()[3]-start),warnings=paste(unique(warnings),collapse=' | ')),
      iteration_summary(f,method))
    r <- list(fingerprint=fingerprint,summary=s,pip=pip,variant_ids=variants$variant_id,
      retained_indices=keep,cs=cs_table(f,variants,keep),fit=compact(f,length(keep)))
    saveRDS(r,paste0(path,'.partial'));stopifnot(file.rename(paste0(path,'.partial'),path))
    rm(f);invisible(gc())
    cat(format(Sys.time()),'DONE',key,'|',s$n_cs,'CS |',s$status,'\n');flush.console()
  }
  records[[key]] <<- r;invisible(save_summary());r
}
# Reuse verified preceding fits without rerunning them.
records$IW_estimated <- baseline
for(mult in c(2,3)) {
  r <- readRDS(file.path(here,'fixed_eta0_1500_v1',paste0('fixed_',mult,'x.rds')))
  stopifnot(identical(r$variant_ids,variants$variant_id),identical(r$retained_indices,keep),
            isTRUE(all.equal(r$summary$eta0,mult*eta_hat)))
  records[[paste0('IW_eta_',mult,'x')]] <- r
}
records$RSS_L10 <- rss10
invisible(run_fit('RSS',3L));invisible(run_fit('RSS',4L))
has_target <- function(k) any(vapply(records,function(r)
  r$summary$method=='IW' && !is.null(r$summary$multiplier) &&
  r$summary$status=='converged' && r$summary$n_cs==k,logical(1)))
# Coarse increasing grid, stopping when all requested counts have been observed.
for(mult in c(4,5,6,8,10,15,20,30,50,100,200,500,1000,10000,1e8/eta_hat)) {
  if(all(vapply(3:5,has_target,logical(1)))) break
  invisible(run_fit('IW',mult))
  # If adjacent evaluated points straddle a missing target, inspect their midpoint.
  # This is a local search, not an assumption that the full path is monotone.
  for(step in seq_len(6)) {
    t <- save_summary();t <- t[t$method=='IW' & is.finite(t$multiplier) & t$status=='converged',]
    t <- t[order(t$multiplier),];candidate <- numeric()
    for(k in (3:5)[!vapply(3:5,has_target,logical(1))]) {
      if(nrow(t)>1) for(j in seq_len(nrow(t)-1)) {
        if((t$n_cs[j]-k)*(t$n_cs[j+1]-k)<0) candidate <- c(candidate,mean(t$multiplier[c(j,j+1)]))
      }
    }
    if(!length(candidate)) break
    invisible(run_fit('IW',candidate[1]))
  }
}
tab <- save_summary()
chosen <- character()
for(k in 3:5) {
  z <- tab[tab$method=='IW' & tab$status=='converged' & tab$n_cs==k & is.finite(tab$multiplier),]
  if(nrow(z)) chosen <- c(chosen,z$setting[which.min(z$multiplier)])
}
if(length(chosen)<3) warning('Some requested CS counts were not found; inspect tuning_path.tsv.')
selected <- c(chosen,'RSS_L3','RSS_L4','RSS_L10')
write.table(tab[match(selected,tab$setting),],file.path(out,'selected_fits.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
pips <- variants
for(key in names(records)) pips[[key]] <- records[[key]]$pip
write.table(pips,file.path(out,'pip_vectors.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
cs <- do.call(rbind,lapply(names(records),function(key) {
  x<-records[[key]]$cs;if(nrow(x)) cbind(setting=key,x) else NULL
}))
write.table(cs,file.path(out,'cs_members.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
plot_one <- function(key) {
  r<-records[[key]];s<-r$summary;x<-seq_len(nrow(variants))
  title <- if(s$method=='IW') sprintf('IW | eta0 = %.3g x baseline | %d CS',s$multiplier,s$n_cs) else
    sprintf('RSS | L = %d | %d CS',s$L %||% 10L,s$n_cs)
  plot(x,r$pip,type='n',ylim=c(-.035,1.045),xlab='Variant index',ylab='PIP',main=title,cex.main=1)
  if(s$method=='IW') mtext(sprintf('eta0 = %.2f; lambda = %.5f',s$eta0,s$lambda),side=3,line=.4,cex=.85)
  abline(h=seq(0,1,.2),v=seq(0,nrow(variants),500),col='grey90',lty=3)
  points(x,r$pip,pch=16,cex=.45,col='grey20')
  sets<-unique(r$cs$CS);cols<-hcl.colors(max(1,length(sets)),'Dynamic')
  for(i in seq_along(sets)) {
    j<-r$cs$variant_index[r$cs$CS==sets[i]];points(j,r$pip[j],pch=1,col=cols[i],cex=1.15,lwd=1.4)
  }
  j<-which(variants$variant_id %in% rss_in$cs$variant_id & is.finite(r$pip))
  points(j,r$pip[j],pch=16,col='#C62828',cex=.6);rug(j,col='#C62828',ticksize=.025)
}
draw <- function(keys,nrow=2L) {
  par(mfrow=c(nrow,3),mar=c(4.2,4.1,4,.8),oma=c(2,0,2.5,0),las=1)
  for(key in keys) plot_one(key)
  mtext('APOE | reference n = 1,500 | replication 1',outer=TRUE,side=3,line=.3,font=2)
  mtext('Red points/ticks: in-sample RSS CS variants. Colored outlines: within-fit credible sets.',outer=TRUE,side=1,line=.6,cex=.85)
}
pdf(file.path(figdir,'APOE_R1500_eta0_tuning_and_RSS.pdf'),width=16,height=10,pointsize=13,useDingbats=FALSE)
draw(selected)
dev.off()
png(file.path(figdir,'APOE_R1500_eta0_tuning_and_RSS.png'),width=2400,height=1500,res=150)
draw(selected);dev.off()
print(tab,row.names=FALSE)
cat('Figures:',figdir,'\n')
