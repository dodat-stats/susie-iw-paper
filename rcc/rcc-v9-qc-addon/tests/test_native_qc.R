.libPaths(c(Sys.getenv('RCC_R_LIBRARY'),.libPaths()))
source('fit.R')
stopifnot(as.character(packageVersion('susieR'))=='0.16.6')
cfg <- read_json('config.json');N <- 200000L;p <- 60L
R <- outer(seq_len(p),seq_len(p),function(i,j) .9^abs(i-j))
tab <- data.frame(variant_index=seq_len(p)-1L,study_variant_index=2L*(seq_len(p)-1L),
                  causal=c(1L,1L,rep(0L,p-2)),v=c(20,rep(0,p-1))/sqrt(N))
tmp <- tempfile('v9-native-qc-');dir.create(tmp)
ld <- file.path(tmp,'R.bin');writeBin(as.double(R),ld,size=8L,endian='little')
job <- list(N=N,N_ref=250L,p=p,ld=ld,python=Sys.getenv('QC_TEST_PYTHON',unset=Sys.which('python')),
            identifiers=list(panel='ref_250'))
for(method in cfg$methods) {
  out <- file.path(tmp,method);dir.create(out)
  fit <- fit_qc_rss(method,tab,R,job,cfg$fitting,cfg$qc,out)
  stopifnot(length(fit$pip)==p,all(is.finite(fit$pip)),
    all(fit$pip[setdiff(seq_len(p),fit$qc_keep)]==0),
    all(unlist(fit$sets$cs) %in% fit$qc_keep),
    fit$qc_causal_removed==sum(tab$causal[setdiff(seq_len(p),fit$qc_keep)]))
  if(method=='DENTIST + RSS') stopifnot(any(grepl('GWAS_group_p=0.01',readLines(file.path(out,'dentist.log')),fixed=TRUE)))
  if(method=='DENTIST-S + RSS') stopifnot(fit$slalom$slalom_suspicious,fit$qc_n_removed>0)
  stopifnot(!length(list.files(out,pattern='\\.bin$',recursive=TRUE)))
  cat(method,': native execution passed; removed',fit$qc_n_removed,'SNPs\n')
}
# No filtering must reproduce the unchanged v9 baseline RSS fit exactly.
tab$v <- R[,1]*10/sqrt(N)
out <- file.path(tmp,'no_filter');dir.create(out)
a <- fit_qc_rss('DENTIST-S + RSS',tab,R,job,cfg$fitting,cfg$qc,out)
b <- fit_model('RSS',tab$v,R,N,'ref_250',cfg$fitting)
stopifnot(a$qc_n_removed==0,identical(a$pip,b$pip),identical(a$elbo,b$elbo),identical(a$sets,b$sets))
# Exercise zero-retained and singleton outcomes without asking the QC algorithm
# to produce an artificial all-filtered example.
original <- dentist_locus
for(nkeep in c(0L,1L)) {
  dentist_locus <- function(...,output_prefix) {
    log <- paste0(output_prefix,'.log');writeLines('test-only QC output',log)
    list(keep=if(nkeep) 2L else integer(),statistics=data.frame(index=seq_len(p)),
         settings=list(test=TRUE),diagnostics=list(log=log))
  }
  out <- file.path(tmp,paste0('retained_',nkeep));dir.create(out)
  f <- fit_qc_rss('DENTIST + RSS',tab,R,job,cfg$fitting,cfg$qc,out)
  stopifnot(f$qc_n_retained==nkeep,all(is.finite(f$pip)))
  if(!nkeep) stopifnot(!f$rss_fitted,length(f$sets$cs)==0,all(f$pip==0))
}
dentist_locus <- original
unlink(tmp,recursive=TRUE)
cat('PASS: native QC/RSS, exact unfiltered v9 equivalence, SNP mapping, removed causal counts, empty/singleton cases, no LD in outputs.\n')
