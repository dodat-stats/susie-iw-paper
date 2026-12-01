Sys.setenv(OMP_NUM_THREADS=4,OPENBLAS_NUM_THREADS=4,MKL_NUM_THREADS=4,VECLIB_MAXIMUM_THREADS=4)
source('fit_models.R');source('analysis_config.R')
main <- function(a=commandArgs(trailingOnly=TRUE)) {
  selection<-parse_model_args(a)
  root<<-trimws(readLines('run_root.txt',warn=FALSE)[1])
  item<-load_locus(selection$locus)
  record<-run_one(item,selection$panel,selection$method)
  path<-file.path('fits',fit_run_id,selection$locus,paste0(selection$panel,'_',selection$method,'.status.json'))
  jsonlite::write_json(list(status=record$status,signature=record$signature),path,auto_unbox=TRUE)
  print(summary_row(record))
  print(save_report(read_saved_records(item),item))
  if(record$status=='error') stop(record$error)
}
if(sys.nframe()==0L) main()
