out <- 'output/pdf/ldl_simulation_matched_update'
data <- read.delim(file.path(out,'per_fit_metrics.tsv'),check.names=FALSE)
data$condition <- as.character(data$condition)
audit <- read.delim(file.path(out,'reference_audit.tsv'))
write_tsv <- function(x,name) write.table(x,file.path(out,name),sep='\t',quote=FALSE,row.names=FALSE)
groups <- split(data,paste(data$locus,data$method,data$condition,sep='|'))
agg <- do.call(rbind,lapply(groups,function(x) {
  cbind(x[1,c('locus','method','condition','baseline_n_cs')],
        as.data.frame(lapply(x[,c('coverage_numerator','coverage_denominator',
          'recovery_numerator','recovery_denominator','cs_size_sum','n_cs')],sum)),
        n_fits=nrow(x))
}))
write_tsv(agg,'per_locus_counts.tsv')
set.seed(20261115)
B <- 5000L
single <- audit$locus[audit$group=='single'];multiple <- audit$locus[audit$group=='multiple']
stopifnot(length(single)==11L,length(multiple)==7L)
weights <- function(n) t(replicate(B,tabulate(sample.int(n,n,replace=TRUE),nbins=n)))
ws <- weights(length(single));wm <- weights(length(multiple))
specs <- list(single=list(loci=single,w=ws),multiple=list(loci=multiple,w=wm),
              all_supported=list(loci=c(single,multiple),w=cbind(ws,wm)))
results <- list()
for(group in names(specs)) {
  spec <- specs[[group]]
  for(method in c('RSS','IW','RSparsePro')) for(condition in c('in_sample','5000','1500','500')) {
    x <- agg[agg$method==method & agg$condition==condition,]
    x <- x[match(spec$loci,x$locus),]
    stopifnot(!anyNA(x$locus),all(x$n_fits==if(condition=='in_sample') 1L else 10L))
    pairs <- list(mean_cs=c('n_cs','n_fits'),coverage=c('coverage_numerator','coverage_denominator'),
                  signal_recovery=c('recovery_numerator','recovery_denominator'),
                  mean_cs_size=c('cs_size_sum','n_cs'))
    for(metric in names(pairs)) {
      fields <- pairs[[metric]];num <- x[[fields[1]]];den <- x[[fields[2]]]
      boot <- as.vector(spec$w %*% num)/as.vector(spec$w %*% den)
      good <- is.finite(boot)
      ci <- if(any(good)) quantile(boot[good],c(.025,.975),names=FALSE) else c(NA_real_,NA_real_)
      results[[length(results)+1L]] <- data.frame(group=group,method=method,condition=condition,
        metric=metric,estimate=if(sum(den)>0) sum(num)/sum(den) else NA_real_,
        lower=ci[1],upper=ci[2],n_loci=nrow(x),n_fits=sum(x$n_fits),bootstrap_valid=sum(good))
    }
  }
}
results <- do.call(rbind,results);write_tsv(results,'pooled_summary.tsv')
saveRDS(list(seed=20261115,B=B,weights=specs),file.path(out,'bootstrap_design.rds'))
