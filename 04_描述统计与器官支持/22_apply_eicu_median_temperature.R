stopifnot(Sys.getenv('RSTUDIO') == '1')
library(data.table)
R <- '/path/to/VNERi'
W <- file.path(R,'数据和代码/table_expansion_20261031')
U <- file.path(R,'数据和代码/table1_S3_update_20261101')
P <- file.path(R,'Manuscript_results_20261029')
O <- file.path(P,'table_expansion_20261031')
rd <- function(p) fread(p,na.strings=c('','NA','NaN','NULL'))
before <- as.data.table(readRDS(file.path(U,'backup/table_analysis_data.rds')))
full <- copy(before)
et <- rd(file.path(U,'private/eicu_temperature_supplied.csv'))
stopifnot(nrow(et)==976L,!anyDuplicated(et$patientunitstayid),
          setequal(et$patientunitstayid,full[database=='eicu',id]))
et[,temp:=fifelse(is.finite(temperature_median)&temperature_median>=30&temperature_median<=43,
                 temperature_median,NA_real_)]
full[database=='eicu',temp:=et$temp[match(id,et$patientunitstayid)]]
stopifnot(sum(is.finite(full[database=='eicu',temp]))==976L)
others <- setdiff(names(full),'temp')
stopifnot(identical(before[,..others],full[,..others]),
          identical(before[database!='eicu',temp],full[database!='eicu',temp]))
spec <- rd(file.path(O,'audit/table_variable_specification.csv'))
if(!'missingness_figure' %in% names(spec))spec[,missingness_figure:=main]
removed <- c('albumin','calcium','bilirubin','ast','inr')
spec[variable %in% removed,main:=FALSE]
stopifnot(sum(spec$main)==60L,sum(spec$missingness_figure)==65L)

# Reuse only the existing statistical function definitions, not its extraction or model code.
expr <- parse(file.path(W,'scripts/08_tables_RStudio.R'))
wanted <- c('fmtp','summaryone','smdone','testone','maketable')
loaded <- character()
for(ex in expr){
  if(is.call(ex)&&identical(ex[[1]],as.name('<-'))&&is.symbol(ex[[2]])&&
     as.character(ex[[2]]) %in% wanted){eval(ex);loaded<-c(loaded,as.character(ex[[2]]))}
}
stopifnot(setequal(loaded,wanted))
pairout<-list();tests<-list();missing<-list();numout<-list()
t1<-maketable(full,'database',c('mimic','eicu','hirid'),'Table 1',spec[main==TRUE])
setnames(t1,c('mimic','eicu','hirid'),c('MIMIC-IV (n = 4871)','eICU-CRD (n = 976)','HiRID (n = 1902)'))
stopifnot(nrow(t1)==60L)
old_t1<-fread(file.path(U,'backup/Manuscript_results_20261029/table_expansion_20261031/tables/Table_1_expanded.csv'),colClasses='character')
removed_labels<-spec[variable %in% removed,label]
old_compare<-old_t1[!Characteristic %in% c(removed_labels,'Temperature, °C')]
stopifnot(isTRUE(all.equal(old_compare,t1[Characteristic!='Temperature, °C'],check.attributes=FALSE)))
fwrite(t1,file.path(O,'tables/Table_1_expanded.csv'))
for(db in c('mimic','eicu','hirid')){
  tab<-maketable(full[database==db],'trajectory',paste0('C',1:6),paste0('Table S2-',db),spec)
  n<-table(factor(full[database==db]$trajectory,levels=paste0('C',1:6)))
  setnames(tab,paste0('C',1:6),paste0('C',1:6,' (n = ',as.integer(n),')'))
  old<-fread(file.path(U,'backup/Manuscript_results_20261029/table_expansion_20261031/tables',paste0('Table_S2_',db,'_six_classes.csv')),colClasses='character')
  keep<-if(db=='eicu')tab$Characteristic!='Temperature, °C'else rep(TRUE,nrow(tab))
  stopifnot(isTRUE(all.equal(old[keep],tab[keep],check.attributes=FALSE)))
  fwrite(tab,file.path(O,'tables',paste0('Table_S2_',db,'_six_classes.csv')))
}
fwrite(rbindlist(pairout),file.path(O,'tables/All_pairwise_SMD.csv'))
fwrite(rbindlist(tests),file.path(O,'audit/statistical_tests.csv'))
fwrite(rbindlist(missing),file.path(O,'tables/Missingness_by_variable_and_group.csv'))
fwrite(rbindlist(numout),file.path(O,'audit/descriptive_numeric_checks.csv'))
fm<-rbindlist(lapply(spec[missingness_figure==TRUE]$variable,function(v)
  full[,.(n_total=.N,n_observed=sum(is.finite(get(v))),n_missing=sum(!is.finite(get(v))),
          missing_percent=100*mean(!is.finite(get(v)))),by=database][,variable:=v]))
setnames(fm,'database','group')
stopifnot(nrow(fm)==195L,all(fm[group=='eicu'&variable=='temp',n_missing]==0L))
fwrite(fm,file.path(O,'tables/Figure_S3_all_assessed_missingness.csv'))
fwrite(spec,file.path(O,'audit/table_variable_specification.csv'))
saveRDS(full,file.path(W,'private/table_analysis_data.rds'))
fwrite(full,file.path(W,'private/table_analysis_data.csv'))
fwrite(full[,.N,by=.(database,trajectory)],file.path(O,'audit/frozen_class_counts.csv'))
screen<-rd(file.path(O,'audit/value_screening.csv'))
screen[database=='eicu'&variable=='temp',`:=`(records=976L,rejected=0L)]
fwrite(screen,file.path(O,'audit/value_screening.csv'))
writeLines(c('RStudio execution confirmed',as.character(Sys.time()),capture.output(sessionInfo())),file.path(O,'audit/RStudio_session.txt'))
fwrite(t1[Characteristic=='Temperature, °C'],file.path(U,'audit/temperature_updated_summary.csv'))
fwrite(rbindlist(tests)[variable=='temp'],file.path(U,'audit/temperature_tests.csv'))
fwrite(fm[variable=='temp'],file.path(U,'audit/temperature_missingness.csv'))
cat('TABLE 1 UPDATE COMPLETE: 60 rows; S3 retains all 65 assessed variables.\n')
print(t1[Characteristic=='Temperature, °C'])
print(fm[variable=='temp'])
