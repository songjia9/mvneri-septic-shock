stopifnot(Sys.getenv('RSTUDIO')=='1')
library(data.table)
R <- '/path/to/VNERi'; W <- file.path(R,'数据和代码/table_expansion_20261031'); F <- file.path(R,'数据和代码/model4871_refresh_20261018'); D <- file.path(R,'数据和代码'); O <- file.path(R,'Manuscript_results_20261029/table_expansion_20261031')
rd <- function(p) fread(p,na.strings=c('','NA','NaN','NULL'))
for(z in c('tables','audit','documents'))dir.create(file.path(O,z),recursive=TRUE,showWarnings=FALSE)
defs<-rd(file.path(W,'audit/variable_definitions.csv'));qc<-list()
# Aggregate each patient's raw values, with within-hour invasive BP priority.
values<-function(db){
 if(db=='hirid') z<-rd(file.path(W,'private/hirid_values.csv')) else z<-rbindlist(list(rd(file.path(W,paste0('private/',db,'_vitals.csv'))),rd(file.path(W,paste0('private/',db,'_labs.csv')))),fill=TRUE)
 stopifnot(all(z$hour_decimal>=0 & z$hour_decimal<24))
 z<-merge(z,defs[,.(variable,low,high,aggregation)],by='variable',all.x=TRUE);stopifnot(!anyNA(z$aggregation))
 z[,accepted:=is.finite(value)&value>=low&value<=high]
 qc[[db]]<<-z[,.(records=.N,rejected=sum(!accepted)),by=variable][,database:=db]
 z<-unique(z[accepted==TRUE,.(id,hour_decimal,variable,value,priority,aggregation)])
 z[is.na(priority),priority:=0L];z[,hour:=floor(hour_decimal)]
 z[,best_priority:=min(priority),by=.(id,variable,hour)];z<-z[priority==best_priority]
 z<-z[,.(value=if(aggregation[1]=='max')max(value)else if(aggregation[1]=='min')min(value)else median(value)),by=.(id,variable)]
 dcast(z,id~variable,value.var='value')
}
m<-rd(file.path(W,'private/mimic_core.csv'));e<-rd(file.path(W,'private/eicu_core.csv'))
hc<-rd(file.path(F,'inputs/hirid_validation_cohort_summary_1902.csv'));setnames(hc,'patientid','id')
h<-hc[,.(id,age,sex,sofa_non_cv,baseline_lactate=lactate_max,weight_kg,valid_windows=n_win,icu_death)]
hp<-rd(file.path(F,'hirid/hirid_ng6_frozen_assignment_1902.csv'));setnames(hp,'patientid','id');hp[,class_number:=as.integer(sub('C','',class))]
h<-merge(h,hp[,.(id,class_number)],by='id');stopifnot(nrow(h)==1902)
hs<-rd(file.path(D,'hirid_q3b_v1_3_results/hirid_q3b_sofa_baseline.csv'));setnames(hs,'patientid','id');hs<-hs[,.(id,sofa_resp=resp,sofa_coag=coag,sofa_liver=liver,sofa_cns=cns,sofa_renal=renal)];h<-merge(h,hs,by='id',all.x=TRUE)
ha<-rd(file.path(W,'private/hirid_aux.csv'));hh<-ha[variableid==10000450 & value>=80 & value<=250][order(abs(hour_decimal),hour_decimal),.(height_cm=value[1]),by=id];h<-merge(h,hh,by='id',all.x=TRUE)
# Treat no record as no documented evidence, not proof of absence of the intervention.
hvent<-unique(ha[hour_decimal>=0 & hour_decimal<24 & ((variableid==3845 & value %in% c(2:8,10:15,17))|(variableid==15001552 & value %in% c(1,2))),id])
hrx<-rd(file.path(W,'private/hirid_steroid_records.csv'));hdrug<-unique(hrx[givendose>0 & bitwAnd(as.integer(recordstatus),34L)==0L & tolower(trimws(route)) %in% c('iv-inf','cv-inf','iv-inj','cv-inj'),id])
h[,`:=`(vent_24h=as.integer(id %in% hvent),steroid_24h=as.integer(id %in% hdrug),gender=sex,icu_to_tv_h=NA_real_,hosp_death=NA_real_)]
e<-merge(e,rd(file.path(W,'private/eicu_treatments.csv')),by='id',all.x=TRUE);e[,age:=ifelse(trimws(age)=='> 89',91.4,suppressWarnings(as.numeric(age)))];e[,`:=`(hosp_death=hospital_death,valid_windows=w_valid_n,icu_to_tv_h=tv_offset/60)]
# Explicit outcomes: crude status in complete trajectory cohorts; no landmark substitution.
m[,icu_los_days:=as.numeric(difftime(as.POSIXct(outtime),as.POSIXct(intime),units='days'))];m[,hosp_los_days:=as.numeric(difftime(as.POSIXct(dischtime),as.POSIXct(admittime),units='days'))]
e[,`:=`(icu_los_days=unitdischargeoffset/1440,hosp_los_days=NA_real_)]
# eICU admission-to-discharge offsets are retrieved in the source patient table separately.
elos<-rd(file.path(W,'private/eicu_hospital_los.csv'));e<-merge(e,elos,by='id',all.x=TRUE);e[,hosp_los_days:=hospital_los_days];e[hospital_time_conflict==1,hosp_los_days:=NA_real_]
# Latest descriptive MIMIC rule: hospital admission-to-discharge interval only.
m[!is.finite(hosp_los_days) | hosp_los_days<0,hosp_los_days:=NA_real_]
# SOFA correction 2026-10-31: descriptive full 24h maximum is distinct from baseline adjustment.
SC<-file.path(D,'sofa_correction_20261031/private')
cb<-rd(file.path(SC,'mimic_corrected_baseline_sofa.csv'));setnames(cb,'stay_id','id')
for(v in c('sofa_non_cv','sofa_resp','sofa_coag','sofa_liver','sofa_cns','sofa_renal'))m[,(v):=cb[[v]][match(id,cb$id)]]
mm<-rd(file.path(SC,'mimic_full_sofa_max_24h.csv'));setnames(mm,'stay_id','id')
m<-merge(m,mm[,.(id,sofa_full_max_24h)],by='id',all.x=TRUE)
ee<-rd(file.path(SC,'eicu_full_sofa_max_24h.csv'));e<-merge(e,ee[,.(id,sofa_full_max_24h)],by='id',all.x=TRUE)
hh<-rd(file.path(SC,'hirid_full_sofa_max_24h.csv'));h<-merge(h,hh[,.(id,sofa_full_max_24h)],by='id',all.x=TRUE)
# Investigator-approved 2026-10-31 Excel update; first ICU day SAPS II confirmed.
# These columns update descriptive tables only, not frozen prognosis model inputs.
SX<-file.path(D,'eicu_scores_table1_20261031/private')
es<-rd(file.path(SX,'eicu_table1_additions.csv'))
stopifnot(nrow(es)==976,!anyDuplicated(es$patientunitstayid),setequal(e$id,es$patientunitstayid))
source_map<-c(sapsii='sapsii',charlson='charlson',myocardial_infarct='myocardial_infarct',congestive_heart_failure='congestive_heart_failure',cerebrovascular_disease='cerebrovascular_disease',chronic_pulmonary_disease='chronic_pulmonary_disease',renal_disease='renal_disease',diabetes='diabetes',liver_disease='liver_disease',cancer='malignant_cancer')
for(v in names(source_map)){e[,(v):=es[[source_map[[v]]]][match(id,es$patientunitstayid)]];stopifnot(!anyNA(e[[v]]))}
stopifnot(all(e$sapsii>=0 & e$sapsii<=163),all(e$charlson>=0),all(unlist(e[,setdiff(names(source_map),c('sapsii','charlson')),with=FALSE]) %in% c(0,1)))
for(db in c('mimic','eicu')){
 ht<-rd(file.path(SX,paste0(db,'_hypertension.csv')));x<-if(db=='mimic')m else e
 stopifnot(!anyDuplicated(ht$id),setequal(x$id,ht$id))
 x[,hypertension:=ht$hypertension[match(id,ht$id)]]
 stopifnot(!anyNA(x$hypertension),all(x$hypertension %in% c(0,1)))
 if(db=='mimic')m<-x else e<-x
}
stopifnot(sum(m$hypertension)==3102,sum(e$hypertension)==428)
coh<-list(mimic=m,eicu=e,hirid=h)
# Descriptive table only: invasive ventilation replaces the previous broad-support row.
for(db in names(coh)){iv<-rd(file.path(D,'table_completion_20261031/private',paste0(db,'_invasive_vent.csv')));coh[[db]]<-merge(coh[[db]],iv[,.(id,invasive_vent_24h)],by='id',all.x=TRUE)}
# Preserve the existing infection-site classification (including unknown); no re-extraction.
for(db in c('mimic','eicu')){stopifnot(all(coh[[db]]$infection_site %in% c('lung','abdominal','urinary','bloodstream','other','unknown')));for(site in c('lung','abdominal','urinary','bloodstream','other','unknown'))coh[[db]][,(paste0('infection_',site)):=as.integer(infection_site==site)]}
for(db in names(coh)){
 x<-coh[[db]];stopifnot(!anyDuplicated(x$id));x<-merge(x,values(db),by='id',all.x=TRUE)
 x[,`:=`(database=db,trajectory=paste0('C',class_number),female=as.numeric(tolower(gender) %in% c('female','f')))]
 x[!tolower(gender) %in% c('female','f','male','m'),female:=NA_real_]
 x[!is.finite(weight_kg)|weight_kg<=0|weight_kg>300,weight_kg:=NA_real_];x[!is.finite(height_cm)|height_cm<80|height_cm>250,height_cm:=NA_real_]
 x[,bmi:=weight_kg/(height_cm/100)^2];x[!is.finite(bmi)|bmi<10|bmi>80,bmi:=NA_real_]
 coh[[db]]<-x
}
# Fixed analysis-window exposure inputs; no drug conversion or trajectory refitting.
hourfiles<-list(mimic=file.path(D,'septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/hourly.csv'),eicu=file.path(D,'eicu_external_validation/orders_2237_shock72_io_external_ng6/hourly_mvneri.csv'),hirid=file.path(D,'hirid_q3_v1_3_parts_abc/hirid_q3_nee_hourly.csv'))
for(db in names(coh)){
 z<-rd(hourfiles[[db]]);setnames(z,if(db=='mimic')'stay_id'else if(db=='eicu')'patientunitstayid'else'patientid','id');z<-z[id %in% coh[[db]]$id]
 if(db=='mimic')z<-z[observation_hours>0]
 if(db=='eicu'){z<-z[after_icu_exit==0];z[nee_computable!=1,nee:=NA_real_]}
 if(db=='hirid'){setnames(z,c('ne_ugkgmin','epi_ugkgmin','vaso_umin'),c('ne','epi','vaso'));z[,phe:=NA_real_]}
 for(dr in c('ne','epi','vaso','phe')) {
   v<-as.integer(z[[dr]]>0)
   if(db=='eicu'){fl<-as.character(z[[paste0(dr,'_flag')]]);v[fl%in%c('unknown_mlhr','unknown_unit','unknown_incompatible')]<-1L;v[fl%in%'unknown_rate']<-NA_integer_}
   z[,(paste0(dr,'_evidence')):=v]
 }
 ever<-function(v) if(any(v==1,na.rm=TRUE))1L else if(anyNA(v))NA_integer_ else 0L
 zz<-z[,.(nee_median=if(any(is.finite(nee)))median(nee[is.finite(nee)])else NA_real_,ne_use=ever(ne_evidence),epi_use=ever(epi_evidence),vaso_use=ever(vaso_evidence),phe_use=ever(phe_evidence)),by=id]
 coh[[db]]<-merge(coh[[db]],zz,by='id',all.x=TRUE)
}
wl<-rd(file.path(D,'septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/main_long.csv'));wm<-wl[,.(mvneri_first=if(any(t==1))value[t==1][1]else NA_real_,mvneri_median=median(value)),by=.(id=stay_id)]
we<-melt(e,id.vars='id',measure.vars=sprintf('w%02d_med',1:12),variable.name='window',value.name='value',na.rm=TRUE)[,.(mvneri_first=if(any(window=='w01_med'))value[window=='w01_med'][1]else NA_real_,mvneri_median=median(value)),by=id]
wh<-rd(file.path(F,'inputs/hirid_validation_windows_1902.csv'))[,.(mvneri_first=if(any(window==1))mvneri_med[window==1][1]else NA_real_,mvneri_median=median(mvneri_med)),by=.(id=patientid)]
for(db in names(coh))coh[[db]]<-merge(coh[[db]],switch(db,mimic=wm,eicu=we,hirid=wh),by='id',all.x=TRUE)
# User-confirmed minimum: hourly mVNERi, not minimum two-hour window median.
for(db in names(coh)){
 f<-if(db=='hirid')file.path(D,'hirid_q3d_v1_3_results/hirid_q3d_mvneri_hourly.csv')else hourfiles[[db]];z<-rd(f);setnames(z,if(db=='mimic')'stay_id'else if(db=='eicu')'patientunitstayid'else'patientid','id');
 if(db=='eicu'){setnames(z,'hr','hour');z<-z[after_icu_exit==0 & nee_computable==1 & valid==1]}
 if(db=='mimic')z<-z[observation_hours>0]
 z<-z[id %in% coh[[db]]$id & hour>=0 & hour<24 & is.finite(mvneri) & mvneri>0]
 zz<-z[,.(mvneri_min=min(mvneri),mvneri_hours=.N),by=id];stopifnot(!anyDuplicated(z[,.(id,hour)]));coh[[db]]<-merge(coh[[db]],zz,by='id',all.x=TRUE)
}
stopifnot(nrow(coh$mimic)==4871,nrow(coh$eicu)==976,nrow(coh$hirid)==1902,sum(coh$hirid$icu_death,na.rm=TRUE)==351,sum(is.na(coh$hirid$icu_death))==35)
# Investigator-supplied median temperature replaces the prior eICU extraction.
et<-rd(file.path(D,'table1_S3_update_20261101/private/eicu_temperature_supplied.csv'))
stopifnot(nrow(et)==976,!anyDuplicated(et$patientunitstayid),setequal(coh$eicu$id,et$patientunitstayid))
et[,temp:=fifelse(is.finite(temperature_median)&temperature_median>=30&temperature_median<=43,temperature_median,NA_real_)]
coh$eicu[,temp:=et$temp[match(id,et$patientunitstayid)]]
# MIMIC investigator-supplied height/weight/dates: descriptive statistics only.
MU<-file.path(D,'mimic_anthropometry_los_update_20261101')
source(file.path(MU,'apply_mimic_update.R'),local=TRUE)
coh$mimic<-apply_mimic_descriptive_update(coh$mimic,rd(file.path(MU,'private/mimic_replacement_values.csv')))$data
qc$eicu<-qc$eicu[variable!='temp']
qc$eicu<-rbind(qc$eicu,data.table(variable='temp',records=976L,rejected=sum(is.na(et$temp)),database='eicu'))
fwrite(rbindlist(qc),file.path(O,'audit/value_screening.csv'))
# Table specification: continuous values stay un-imputed and un-winsorized.
sp<-list();add<-function(v,label,sec,type='continuous',digits=1,main=TRUE){sp[[length(sp)+1]]<<-data.table(variable=v,label=label,section=sec,type=type,digits=digits,main=main)}
add('age','Age, years','Demographics');add('female','Female sex, n (%)','Demographics','binary');add('weight_kg','Weight, kg','Demographics');add('bmi','BMI, kg/m²','Demographics')
add('baseline_lactate','Lactate, mmol/L (baseline)','Laboratory values (first 24 h)');add('sofa_full_max_24h','SOFA score (maximum, first 24 h)','Severity scores');add('sapsii','SAPS II score (first ICU day)','Severity scores');add('charlson','Charlson comorbidity index','Severity scores')
for(i in seq_len(nrow(defs))){d<-defs[i];add(d$variable,paste0(d$label,if(d$aggregation=='median')''else paste0(' (',d$aggregation,')')),d$section,digits=if(d$variable=='inr')2 else 1)}
for(v in c('invasive_vent_24h','steroid_24h','crrt_24h'))add(v,switch(v,invasive_vent_24h='Invasive mechanical ventilation, n (%)',steroid_24h='Corticosteroid use, n (%)',crrt_24h='CRRT, n (%)'),'Treatment and interventions','binary')
for(v in c('ne_use','epi_use','vaso_use','phe_use'))add(v,switch(v,ne_use='Norepinephrine use, n (%)',epi_use='Epinephrine use, n (%)',vaso_use='Vasopressin use, n (%)',phe_use='Phenylephrine use, n (%)'),'Vasopressor treatment and mVNERi','binary')
add('nee_median','NEE, µg/kg/min (median)','Vasopressor treatment and mVNERi',digits=3)
add('mvneri_first','mVNERi, first 2-h window','Vasopressor treatment and mVNERi',digits=2);add('mvneri_median','mVNERi (median)','Vasopressor treatment and mVNERi',digits=2);add('mvneri_min','mVNERi (minimum)','Vasopressor treatment and mVNERi',digits=2);add('valid_windows','Number of valid 2-h windows','Vasopressor treatment and mVNERi',digits=0)
add('icu_death','ICU mortality, n (%)','Outcomes','binary');add('hosp_death','Hospital mortality, n (%)','Outcomes','binary');add('icu_los_days','ICU length of stay, days','Outcomes');add('hosp_los_days','Hospital length of stay, days','Outcomes')
add('sofa_non_cv','Baseline non-cardiovascular SOFA','Additional within-cohort characteristics',main=FALSE)
for(v in c('sofa_resp','sofa_coag','sofa_liver','sofa_cns','sofa_renal'))add(v,switch(v,sofa_resp='Respiratory SOFA',sofa_coag='Coagulation SOFA',sofa_liver='Liver SOFA',sofa_cns='Central nervous system SOFA',sofa_renal='Renal SOFA'),'Additional within-cohort characteristics',main=FALSE)

add('icu_to_tv_h','ICU to vasopressor, hours','Treatment and interventions')
add('sofa_first_day','First-ICU-day total SOFA','Additional within-cohort characteristics',main=FALSE)
comorb_labels<-c(hypertension='Hypertension',myocardial_infarct='Myocardial infarction',congestive_heart_failure='Congestive heart failure',cerebrovascular_disease='Cerebrovascular disease',chronic_pulmonary_disease='Chronic pulmonary disease',renal_disease='Renal disease',diabetes='Diabetes mellitus',liver_disease='Liver disease',cancer='Malignancy')
for(v in names(comorb_labels))add(v,paste0(comorb_labels[v],', n (%)'),'Comorbidities','binary')
for(site in c('lung','abdominal','urinary','bloodstream','other','unknown'))add(paste0('infection_',site),paste0(switch(site,lung='Pulmonary infection',abdominal='Abdominal infection',urinary='Urinary infection',bloodstream='Bloodstream infection',other='Other infection',unknown='Unknown infection site'),', n (%)'),'Infection','binary')
spec<-rbindlist(sp);section_order<-c('Demographics','Vital signs (first 24 h)','Severity scores','Laboratory values (first 24 h)','Comorbidities','Infection','Treatment and interventions','Vasopressor treatment and mVNERi','Outcomes','Additional within-cohort characteristics');stopifnot(all(spec$section %in% section_order));spec<-spec[order(match(section,section_order))];full<-rbindlist(coh,fill=TRUE);for(v in spec$variable)if(!v %in% names(full))full[,(v):=NA_real_]
# Keep all 65 assessed variables for Figure S3; remove only the five requested Table 1 rows.
spec[,missingness_figure:=main]
spec[variable %in% c('albumin','calcium','bilirubin','ast','inr'),main:=FALSE]
# Save row-level audit input only in restricted local working directory, never the manuscript package.
fwrite(full[,c('id','database','trajectory',spec$variable),with=FALSE],file.path(W,'private/table_analysis_data.csv'))
saveRDS(full[,c('id','database','trajectory',spec$variable),with=FALSE],file.path(W,'private/table_analysis_data.rds'))
fwrite(spec,file.path(O,'audit/table_variable_specification.csv'))
fmtp<-function(p)if(is.na(p))'—'else if(p<.001)'<0.001'else sprintf('%.3f',p)
summaryone<-function(x,d){x<-x[is.finite(x)];if(!length(x))return('Not available');if(d$type=='binary')sprintf('%d (%.1f)',sum(x==1),100*mean(x==1))else{q<-quantile(x,c(.25,.5,.75),type=7,names=FALSE);f<-paste0('%.',d$digits,'f');sprintf(paste0(f,' [',f,'–',f,']'),q[2],q[1],q[3])}}
smdone<-function(x,y,binary){x<-x[is.finite(x)];y<-y[is.finite(y)];if(length(x)<2||length(y)<2)return(NA_real_);v1<-if(binary)mean(x)*(1-mean(x))else var(x);v2<-if(binary)mean(y)*(1-mean(y))else var(y);den<-sqrt((v1+v2)/2);num<-abs(mean(x)-mean(y));if(den==0)return(if(num==0)0 else Inf);num/den}
testone<-function(xs,binary,seed){xs<-xs[lengths(xs)>0];if(length(xs)<2)return(list(p=NA_real_,method='Not estimable',g=length(xs)));xx<-unlist(xs);if(length(unique(xx))<2)return(list(p=1,method='Constant variable',g=length(xs)))
 if(!binary)return(list(p=kruskal.test(xs)$p.value,method='Kruskal–Wallis',g=length(xs)))
 tab<-t(vapply(xs,function(x)c(sum(x==0),sum(x==1)),numeric(2)));ch<-suppressWarnings(chisq.test(tab,correct=FALSE))
 if(all(ch$expected>=5))return(list(p=ch$p.value,method='Pearson chi-squared',g=length(xs)))
 if(nrow(tab)==2)return(list(p=fisher.test(tab)$p.value,method='Fisher exact',g=2L))
 set.seed(seed);list(p=fisher.test(tab,simulate.p.value=TRUE,B=200000)$p.value,method='Fisher Monte Carlo (200000)',g=length(xs))
}
pairout<-list();tests<-list();missing<-list();numout<-list()
maketable<-function(dat,group,levels,tag,ss){out<-list()
 for(i in seq_len(nrow(ss))){d<-ss[i];xs<-lapply(levels,function(g){x<-dat[get(group)==g][[d$variable]];x[is.finite(x)]});names(xs)<-levels
  if(sum(lengths(xs))==0)next
  pairs<-combn(seq_along(xs),2,simplify=FALSE);sv<-vapply(pairs,function(ij)smdone(xs[[ij[1]]],xs[[ij[2]]],d$type=='binary'),numeric(1));smd<-if(any(!is.na(sv)))mean(sv[!is.na(sv)])else NA_real_
  seed_index<-if(tag=='Table 1')match(d$variable,spec[missingness_figure==TRUE]$variable)else i
  tt<-testone(xs,d$type=='binary',20261031L+seed_index)
  row<-data.table(Section=d$section,Characteristic=d$label);for(j in seq_along(levels))row[,(levels[j]):=summaryone(xs[[j]],d)]
  row[,`:=`(`P value`=fmtp(tt$p),`Mean |SMD|`=if(is.na(smd))'—'else if(is.infinite(smd))'Inf'else sprintf('%.3f',smd))];out[[length(out)+1]]<-row
  tests[[length(tests)+1]]<<-data.table(table=tag,variable=d$variable,p_value=tt$p,test=tt$method,groups_with_data=tt$g,mean_abs_smd=smd,max_abs_smd=if(any(!is.na(sv)))max(sv,na.rm=TRUE)else NA_real_,estimable_pairs=sum(!is.na(sv)))
  for(k in seq_along(pairs)){ij<-pairs[[k]];pairout[[length(pairout)+1]]<<-data.table(table=tag,variable=d$variable,group1=levels[ij[1]],group2=levels[ij[2]],n1=length(xs[[ij[1]]]),n2=length(xs[[ij[2]]]),abs_smd=sv[k])}
  for(j in seq_along(levels)){n<-nrow(dat[get(group)==levels[j]]);missing[[length(missing)+1]]<<-data.table(table=tag,variable=d$variable,group=levels[j],n_total=n,n_observed=length(xs[[j]]),n_missing=n-length(xs[[j]]),missing_percent=100*(n-length(xs[[j]]))/n);x<-xs[[j]];numout[[length(numout)+1]]<<-data.table(table=tag,variable=d$variable,group=levels[j],n=length(x),mean=if(length(x))mean(x)else NA_real_,sd=if(length(x)>1)sd(x)else NA_real_,median=if(length(x))median(x)else NA_real_)}
 }
 rbindlist(out)
}
t1<-maketable(full,'database',c('mimic','eicu','hirid'),'Table 1',spec[main==TRUE]);setnames(t1,c('mimic','eicu','hirid'),c('MIMIC-IV (n = 4871)','eICU-CRD (n = 976)','HiRID (n = 1902)'));fwrite(t1,file.path(O,'tables/Table_1_expanded.csv'))
for(db in names(coh)){ss<-spec;tab<-maketable(full[database==db],'trajectory',paste0('C',1:6),paste0('Table S2-',db),ss);n<-table(factor(full[database==db]$trajectory,levels=paste0('C',1:6)));setnames(tab,paste0('C',1:6),paste0('C',1:6,' (n = ',as.integer(n),')'));fwrite(tab,file.path(O,'tables',paste0('Table_S2_',db,'_six_classes.csv')))}
fwrite(rbindlist(pairout),file.path(O,'tables/All_pairwise_SMD.csv'));fwrite(rbindlist(tests),file.path(O,'audit/statistical_tests.csv'));fwrite(rbindlist(missing),file.path(O,'tables/Missingness_by_variable_and_group.csv'));fwrite(rbindlist(numout),file.path(O,'audit/descriptive_numeric_checks.csv'))
figure_missingness<-rbindlist(lapply(spec[missingness_figure==TRUE]$variable,function(v)full[,.(n_total=.N,n_observed=sum(is.finite(get(v))),n_missing=sum(!is.finite(get(v))),missing_percent=100*mean(!is.finite(get(v)))),by=database][,variable:=v]))
setnames(figure_missingness,'database','group');fwrite(figure_missingness,file.path(O,'tables/Figure_S3_all_assessed_missingness.csv'))
fwrite(full[,.N,by=.(database,trajectory)],file.path(O,'audit/frozen_class_counts.csv'))
writeLines(c('RStudio execution confirmed',as.character(Sys.time()),capture.output(sessionInfo())),file.path(O,'audit/RStudio_session.txt'))
cat('EXPANDED TABLE STATISTICS COMPLETE\n');print(full[,.(n=.N,ICU_deaths=sum(icu_death,na.rm=TRUE),ICU_unknown=sum(is.na(icu_death)),hospital_deaths=sum(hosp_death,na.rm=TRUE),hospital_unknown=sum(is.na(hosp_death))),by=database]);print(t1)
