source('fit_models.R');source('analysis_config.R')
root<-trimws(readLines('run_root.txt',warn=FALSE)[1])
out<-file.path('fits',fit_run_id);dir.create(out,recursive=TRUE,showWarnings=FALSE)
summaries<-list();members<-list();cs_rows<-list()
pdf(file.path(out,'batch_insample.pdf'),width=12,height=8)
tryCatch({
  for(locus in available_loci) {
    exists_args<-c(shQuote('insample_worker.py'),'exists','--rel',shQuote(paste0('loci/',locus,'/complete.json')))
    ready<-system2(python,exists_args,stdout=TRUE)
    if(!is.null(attr(ready,'status')) || !identical(trimws(tail(ready,1)),'yes')) {
      layout(matrix(1));plot.new();title(locus);text(.5,.5,'Adjusted LD not completed; inspect batch_status.tsv')
      for(method in methods) summaries[[length(summaries)+1L]]<-data.frame(locus=locus,n_samples=NA_integer_,n_variants=NA_integer_,
        panel='in_sample_adjusted',method=method,status='not_prepared',tol=fit_settings$tol,n_iter=NA_integer_,n_iter_total=NA_integer_,n_iter_fallback=NA_integer_,selected_L=NA_integer_,L_max_requested=fit_settings$L_max,
        n_cs=NA_integer_,eta0=NA_real_,lambda=NA_real_,elapsed_seconds=NA_real_,error='',warnings='')
      next
    }
    item<-load_locus(locus);records<-read_saved_records(item)
    plot_screen(records,item)
    for(method in methods) {
      key<-paste('in_sample_adjusted',method,sep='_');r<-records[[key]]
      if(is.null(r)) r<-list(panel='in_sample_adjusted',method=method,status='not_run',fit=NULL,
                           elapsed_seconds=NA_real_,error='',warnings=character())
      row<-summary_row(r);if(is.null(r$fit)) row$n_cs<-NA_integer_
      summaries[[length(summaries)+1L]]<-cbind(locus=locus,n_samples=item$meta$n_samples,n_variants=item$meta$n_variants,row)
      if(is.null(r$fit)) next
      cs<-cs_table(r,item)
      if(nrow(cs)) {
        members[[length(members)+1L]]<-cbind(locus=locus,cs)
        for(set in unique(cs$CS)) {
          a<-cs[cs$CS==set,,drop=FALSE];best<-a[which.max(a$PIP),,drop=FALSE]
          cs_rows[[length(cs_rows)+1L]]<-data.frame(locus=locus,panel=r$panel,method=method,CS=set,size=nrow(a),
            top_variant=best$variant_id,top_pip=best$PIP,
            top_variant_neg_log10_p=item$a$neg_log10_p[match(best$variant_id,item$a$variant_id)])
        }
      }
    }
  }
},finally=dev.off())
write_tab<-function(x,path,empty) {
  value<-if(length(x)) do.call(rbind,x) else empty
  write.table(value,path,sep='\t',quote=TRUE,row.names=FALSE)
}
write_tab(summaries,file.path(out,'batch_summary.tsv'),data.frame())
write_tab(cs_rows,file.path(out,'batch_cs_summary.tsv'),data.frame(locus=character(),panel=character(),method=character(),
          CS=character(),size=integer(),top_variant=character(),top_pip=double(),top_variant_neg_log10_p=double()))
write_tab(members,file.path(out,'batch_cs_members.tsv'),data.frame(locus=character(),panel=character(),method=character(),
          CS=character(),variant_id=character(),position=integer(),PIP=double()))
for(name in c('batch_insample.pdf','batch_summary.tsv','batch_cs_summary.tsv','batch_cs_members.tsv'))
  cloud('push',path=file.path(out,name),rel=paste0('fits/',fit_run_id,'/',name))
cat('Updated',file.path(out,'batch_insample.pdf'),'\n')
