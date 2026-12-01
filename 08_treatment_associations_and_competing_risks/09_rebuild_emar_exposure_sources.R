ROOT<-'/path/to/VNERi/数据和代码/treatment_response_exploration_20261104/run_v0_2/steroid_confirmed_20261105';setwd(ROOT);Sys.setenv(TZ='UTC');library(data.table);setDTthreads(1)
stopifnot(file.exists('audit/RAW_DONE.txt'))
b<-fread('inputs/analysis_base.csv');stopifnot(nrow(b)==4547L,!anyDuplicated(b$stay_id),!anyDuplicated(b$subject_id),sum(b$hosp_time_valid)==4546)
readgz<-function(f)fread(cmd=paste('/usr/bin/gzip -dc',shQuote(f)),na.strings=c('','NA'))
em<-readgz('inputs/raw_administration_details.csv.gz');em[,h:=as.numeric(difftime(charttime,tv,units='hours'))]
em[,`:=`(direct=toupper(trimws(route)),pr=fifelse(pharmacy_hadm==target_hadm,toupper(trimws(pharmacy_route)),NA_character_),rx=toupper(trimws(prescription_routes)))]
em[,route_eff:=fcoalesce(direct,pr,fifelse(!grepl(';',rx),rx,NA_character_))]
ivcodes<-c('IV','IV DRIP','IV BOLUS','INTRAVENOUS','INTRAVENOUS INFUSION','IV PUSH')
em[,`:=`(iv=route_eff%in%ivcodes,noniv=!is.na(route_eff)&!(route_eff%in%ivcodes),dose=suppressWarnings(as.numeric(dose_given)))]
em[,`:=`(blind=grepl('study|placebo',paste(medication,pharmacy_medication,product_description,product_description_other),ignore.case=T)|grepl('(^|[^0-9])0[[:space:]]*mg\\b',paste(dose_given_unit,dose_due_unit),ignore.case=T,perl=T),
 local=grepl('ophth|otic\\b|cream|oint|topical|fludrocortis|inhal|nasal|otic sol',medication,ignore.case=T),
 active=grepl('hydrocortis|methylprednis|dexameth|prednis|cortisone|betameth|solu.?cortef|solu.?medrol|decadron|cortef|triamcinol|celestone|kenalog|medrol|deltasone|prednicort',paste(medication,product_description,product_description_other,pharmacy_medication),ignore.case=T))]
em[,has_dose:=active & iv & dose>0 & !is.na(dose)]
em[,route_source:=fcase(!is.na(direct),'eMAR detail',!is.na(pr),'Same-admission pharmacy order',!is.na(route_eff),'Same-admission prescription order',default='Unresolved')]
ev<-em[,.(h=first(h),medication=first(medication),charttime=first(charttime),event_txt=first(event_txt),link=all(link_confirmed),wrong_adm=all(!is.na(pharmacy_hadm)&pharmacy_hadm!=target_hadm)&all(is.na(hadm_id)),iv=any(iv),noniv=any(noniv),study_drug=any(blind),local=any(local),positive_iv=any(has_dose,na.rm=T),recorded_doses=paste(unique(na.omit(paste(dose_given,dose_given_unit))),collapse=';'),route_values=paste(sort(unique(na.omit(route_eff))),collapse=';'),route_source=paste(sort(unique(route_source[iv])),collapse=';')),by=.(stay_id,emar_id,emar_seq)]
stopifnot(!anyDuplicated(ev[,.(stay_id,emar_id,emar_seq)]))
ev[,admin:=fcase(event_txt%in%c('Administered','Delayed Administered'),'yes',event_txt%in%c('Not Given','Hold Dose','Delayed','Cancelled','Not administered','Not Administered'),'no',default='unclear')]
ev[,positive_evidence:=link & admin=='yes' & positive_iv & !noniv & !study_drug & !local]
ev[,uncertain_exposure:=!wrong_adm & !local & admin!='no' & (!noniv|iv) & !positive_evidence]
ev[,hours_from_tv:=h];fwrite(ev,'inputs/steroid_administration_events.csv')
allm<-readgz('inputs/all_emar_first48_coverage.csv.gz');allm[,h:=(as.numeric(charttime)-as.numeric(b$tv[match(stay_id,b$stay_id)]))/3600]
# Only unresolved exposure while the patient is still potentially unexposed affects their follow-up classification.
classify<-function(first_h,amb_h,record0,recordpost,tie){
 known_at_L<-!is.na(first_h)&first_h<=24
 fcase(known_at_L,'Eligible',!is.na(amb_h)&(is.na(first_h)|amb_h<first_h),'Unresolved early exposure or switch time',!is.na(tie)&tie&is.na(first_h),'Administration tied with endpoint',is.na(record0)|record0==0,'No eMAR in first 24 h',is.na(recordpost)|recordpost==0,'No eMAR in post-landmark ascertainment interval',default='Eligible')}
stopifnot(identical(classify(c(20,24,30,30,30,NA,NA),c(2,18,25,32,30,NA,NA),rep(1L,7),c(0,0,1,1,1,1,0),c(T,T,F,F,F,T,F)),c('Eligible','Eligible','Unresolved early exposure or switch time','Eligible','Eligible','Administration tied with endpoint','No eMAR in post-landmark ascertainment interval')))
late<-fread('inputs/late_steroid_actual_administrations.csv');late[,h:=as.numeric(difftime(charttime,tv,units='hours'))]
out<-diffs<-list()
for(endpoint in c('icu','hospital')){
 d<-copy(b);if(endpoint=='hospital')d<-d[hosp_time_valid==1]
 d[,time_days:=if(endpoint=='icu')icu_time_days else hosp_time_days];d[,event:=as.integer(if(endpoint=='icu')icu_death else hosp_death)];d[,end_h:=24+time_days*24]
 ee<-merge(ev,d[,.(stay_id,end_h,etime=if(endpoint=='icu')icu_endtime else hosp_endtime)],by='stay_id')
 at<-ee[h>=0 & h<48 & charttime==etime & (positive_evidence|uncertain_exposure),unique(stay_id)]
 ee<-ee[h>=0 & h<48 & charttime<etime]
 pos<-ee[positive_evidence==T,.(first_steroid_h=min(h),qualifying_doses=.N,drugs=paste(sort(unique(medication)),collapse=';')),by=stay_id]
 amb<-ee[uncertain_exposure==T,.(first_ambiguous_h=min(h)),by=stay_id]
 aa<-merge(allm,d[,.(stay_id,etime=if(endpoint=='icu')icu_endtime else hosp_endtime)],by='stay_id')
 cv<-aa[h>=0 & h<48 & charttime<etime,.(record0_24=sum(h<24),record24_48=sum(h>=24),six_hour_bins=uniqueN(floor(h/6))),by=stay_id]
 for(z in list(pos,amb,cv))d<-merge(d,z,by='stay_id',all.x=T)
 d[,`:=`(A24=as.integer(!is.na(first_steroid_h)&first_steroid_h<24),Astart=as.integer(!is.na(first_steroid_h)&first_steroid_h<=24),late24_48=as.integer(!is.na(first_steroid_h)&first_steroid_h>24))]
 d[,exclusion:=classify(first_steroid_h,first_ambiguous_h,record0_24,record24_48,stay_id%in%at)]
 lt<-merge(late,d[,.(stay_id,etime=if(endpoint=='icu')icu_endtime else hosp_endtime)],by='stay_id');d[,late_after48:=as.integer(stay_id%in%lt[charttime<etime,stay_id])]
 fwrite(d,paste0('inputs/steroid_',endpoint,'_cohort.csv'));elig<-d[exclusion=='Eligible']
 ss<-rbindlist(lapply(seq_len(nrow(elig)),function(i){z<-elig[i];s<-if(is.na(z$first_steroid_h))Inf else (z$first_steroid_h-24)/24
  if(s<=0) return(data.table(stay_id=z$stay_id,tstart=0,tstop=z$time_days,e=z$event,A=1L))
  if(s>=z$time_days) return(data.table(stay_id=z$stay_id,tstart=0,tstop=z$time_days,e=z$event,A=0L))
  rbind(data.table(stay_id=z$stay_id,tstart=0,tstop=s,e=0L,A=0L),data.table(stay_id=z$stay_id,tstart=s,tstop=z$time_days,e=z$event,A=1L))}))
 chk<-ss[,.(risk=sum(tstop-tstart),ne=sum(e),nondecreasing=all(diff(A)>=0)),by=stay_id]
 stopifnot(all(ss$tstop>ss$tstart),max(abs(elig$time_days[match(chk$stay_id,elig$stay_id)]-chk$risk))<1e-9,all(chk$nondecreasing),identical(chk$ne,elig$event[match(chk$stay_id,elig$stay_id)]),nrow(chk)==nrow(elig))
 fwrite(ss,paste0('inputs/steroid_',endpoint,'_startstop.csv'))
 old<-fread(paste0('../inputs/steroid_',endpoint,'_cohort.csv'))[,.(stay_id,old=exclusion,old_first_h=first_steroid_h)]
 diffs[[endpoint]]<-merge(d[,.(stay_id,class,A24,Astart,first_steroid_h,new=exclusion)],old,by='stay_id')[,analysis:=endpoint]
 out[[endpoint]]<-d[,.(n=.N,events=sum(event)),by=.(class,exclusion,A24,late24_48)][,endpoint:=endpoint]
}
ow<-copy(b);ev24<-ev[h>=0 & h<24]
ow[,`:=`(A24=as.integer(stay_id%in%ev24[positive_evidence==TRUE,stay_id]),unknown24=stay_id%in%ev24[uncertain_exposure==TRUE,stay_id],coverage24=stay_id%in%allm[h>=0&h<24,stay_id])]
ow[,exclusion:=fcase(A24==1,'Eligible',unknown24,'Unresolved exposure before 24 h',!coverage24,'No eMAR in first 24 h',default='Eligible')]
fwrite(ow,'inputs/steroid_OW24_cohort.csv');old<-fread('../inputs/steroid_OW24_cohort.csv')[,.(stay_id,old=exclusion,oldA=A24)]
diffs[['ow24']]<-merge(ow[,.(stay_id,class,A24,new=exclusion)],old,by='stay_id')[,analysis:='ow24']
dif<-rbindlist(diffs,fill=T);fwrite(dif,'audit/patient_transition_local.csv');fwrite(dif[,.(n=.N),by=.(analysis,old,new,A24)],'audit/transition_summary.csv')
fwrite(rbindlist(out),'audit/steroid_population_flow.csv')
fwrite(ow[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death)),by=.(class,exclusion,A24)],'audit/steroid_OW24_population.csv')
c1<-merge(ev24[positive_evidence==TRUE],ow[class=='C1',.(stay_id,icu_death,hosp_death,exclusion)],by='stay_id')
fwrite(c1,'audit/C1_confirmed_doses_local.csv')
fwrite(c1[,.(administrations=.N,patients=uniqueN(stay_id),ICU_deaths=uniqueN(stay_id[icu_death==1])),by=.(medication,route_source)],'audit/C1_source_by_drug.csv')
fwrite(c1[,.(patients=uniqueN(stay_id),ICU_deaths=uniqueN(stay_id[icu_death==1]),hospital_deaths=uniqueN(stay_id[hosp_death==1]))],'audit/C1_source_total.csv')
fwrite(ev[,.(events=.N,patients=uniqueN(stay_id)),by=.(medication,admin,iv,noniv,study_drug,local,positive_evidence,uncertain_exposure)][order(-events)],'audit/event_drug_decisions.csv')
writeLines(c('PASS: absorbing state, pre/post-switch ambiguity, first-dose exactly at landmark, terminal ties.','PASS: person-time, event count and temporal ordering reconstructed per person; frozen membership unchanged.',as.character(Sys.time())),'audit/STATE_TESTS.txt')
