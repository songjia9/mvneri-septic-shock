ROOT<-'/path/to/VNERi/数据和代码/treatment_response_exploration_20261104/run_v0_2/steroid_confirmed_20261105';setwd(ROOT);Sys.setenv(TZ='UTC')
writeLines(c(paste('Started',Sys.time()),paste('RStudio',Sys.getenv('RSTUDIO')),R.version.string),'audit/RSTUDIO_SOURCE_RUN.txt')
for(f in c('sql/52_reaudit.sql','sql/06_late_steroids.sql')){
 status<-system2('/opt/homebrew/bin/duckdb',c('-readonly',shQuote('/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db'),'-f',shQuote(file.path(ROOT,f))),stdout=paste0('logs/',basename(f),'.log'),stderr=paste0('logs/',basename(f),'.err'))
 stopifnot(status==0L)
};writeLines(as.character(Sys.time()),'audit/RAW_DONE.txt')
