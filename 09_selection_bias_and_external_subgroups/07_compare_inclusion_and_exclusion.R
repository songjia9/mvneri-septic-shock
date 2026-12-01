source("修改_1/B1-2_选择偏倚与中心聚类_20261128/scripts/common.R")
base <- "数据和代码/tv_extraction_mimiciv_v1.0_results"
edir <- "数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6"
hdir <- "数据和代码/hirid_q4_v1_3_results"
mr <- fread("修改_1/R1-M2_三库新版入选/private/mimic_source.csv")
setnames(mr,"stay_id","id")
left <- function(x,y) merge(x,y,by="id",all.x=TRUE,sort=FALSE)
read_id <- function(path,id,select=NULL) {
  x <- fread(path,select=select); setnames(x,id,"id"); x
}
m <- left(mr,read_id(file.path(base,"baseline.csv"),"stay_id",c("stay_id","age","gender","sofa_non_cv")))
m <- left(m,read_id(file.path(base,"outcomes.csv"),"stay_id",c("stay_id","icu_death","hosp_death")))
m <- left(m,read_id(work("mimic_specialty_lactate.csv"),"stay_id",c("stay_id","lactate")))
hsm <- read_id(file.path(base,"pressor_hourly.csv"),"stay_id")
hsm[, nee:=ne+epi+.1*phe+.01*dop+2.5*vaso+.125*met+10*ang2]
hsm[m,on="id",end:=pmin(24,(time_numeric(i.obs_end)-time_numeric(i.tv))/3600)]
m <- left(m,hsm[hour>=0 & hour<end & is.finite(nee) & nee>0,.(nee_peak=max(nee)),by=id])
m[, `:=`(sofa=sofa_non_cv, male=as.integer(gender=="M"), in_trajectory=id %in% source_ids("MIMIC-IV"),
        early_icu=(time_numeric(outtime) <= time_numeric(tv)+86400) |
                   (!is.na(icu_death_time) & time_numeric(icu_death_time) <= time_numeric(tv)+86400),
        reason="Duration/windows", database="MIMIC-IV")]
m[, early_typ := fifelse(!early_icu,NA_character_,
                     fifelse(icu_death==1L & !is.na(icu_death_time) &
                         time_numeric(icu_death_time)<=time_numeric(tv)+86400,"Death","Live ICU exit"))]
e <- read_id(file.path(edir,"outcomes_index.csv"),"patientunitstayid")
index <- fread(file.path(edir,"source_shock_2237.csv"),select=c("uniquepid","age_at_first_sepsis_icu","shock_lactate_max_mmol_l"))
stopifnot(!anyDuplicated(index$uniquepid))
e <- merge(index,e,by="uniquepid",all.x=TRUE,sort=FALSE)
e <- left(e, read_id(work("eicu_hospitals_sofa.csv"),"patientunitstayid",c("patientunitstayid","sofa")))
e[, lactate:=shock_lactate_max_mmol_l]
eh <- read_id(file.path(edir,"pressor_hourly.csv"),"patientunitstayid")
eh[, nee:=ne+epi+.1*phe+.01*dop+2.5*vaso]
eh[e[!is.na(id)],on="id",end:=pmin(24,(i.unitdischargeoffset-i.tv_offset)/60)]
e <- left(e,eh[hr>=0 & hr<end & nee_computable==1L & is.finite(nee) & nee>0,.(nee_peak=max(nee)),by=id])
e[, `:=`(age=fcoalesce(as.numeric(fifelse(grepl(">\\s*89",age), "91.4", as.character(age))),
                       as.numeric(age_at_first_sepsis_icu)),
         male=fifelse(gender %chin% c("Male","M"),1L,fifelse(gender %chin% c("Female","F"),0L,NA_integer_)),
         in_trajectory=id %in% source_ids("eICU"), early_icu=unitdischargeoffset<=tv_offset+1440,
         reason=fifelse(is.na(id),"No ICU index","Duration/windows"),hosp_death=hospital_death,
         database="eICU-CRD")]
e[,early_typ:=fifelse(early_icu, fifelse(icu_death==1L,"Death","Live ICU exit"), NA_character_)]
h <- read_id(file.path(hdir,"hirid_q4_shock_cohort.csv"),"patientid")
general <- read_id("/path/to/physionet-data/HiRID_database/hirid/reference/general_table.csv","patientid")
h <- left(h,general[,.(id,sex,age,discharge_status)])
h <- left(h,fread(work("hirid_baseline_sofa.csv")))
mon <- read_id(work("hirid_monitor_all.csv"),"patientid")
h <- left(h,mon)
hh <- read_id("数据和代码/hirid_q3_v1_3_parts_abc/hirid_q3_nee_hourly.csv","patientid")
h <- left(h,hh[hour %in% 0:23 & is.finite(nee) & nee>0,.(nee_peak=max(nee)),by=id])
window <- read_id(file.path(hdir,"hirid_q4_trajectory_windows.csv"),"patientid",c("patientid","window"))
nwin <- window[,.(n=.N),by=id]
nhr <- hh[hour %in% 0:23 & nee>1e-12,.(pos=uniqueN(hour)),by=id]
h <- left(left(h,nwin),nhr)
h[, `:=`(male=as.integer(sex=="M"),icu_death=fcase(discharge_status=="dead",1L,discharge_status=="alive",0L,default=NA_integer_),
         hosp_death=NA_integer_, in_trajectory=id %in% source_ids("HiRID"), database="HiRID",lactate=lactate_max,
         early_icu=is.na(first_seconds_after_landmark),
         reason=fifelse(fcoalesce(n,0L)>=6L & fcoalesce(pos,0L)>=12L &
           !id %in% fread("数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv",select="patientid")$patientid,
            "Assignment unavailable","Duration/windows"))]
h[,early_typ:=fifelse(early_icu,"No post-landmark monitoring","Monitoring documented")]
stopifnot(nrow(m)==7795L,nrow(e)==2237L,nrow(h)==4746L,
          sum(m$in_trajectory)==4863L,sum(e$in_trajectory)==609L,sum(h$in_trajectory)==1877L,
          h[in_trajectory & early_icu,.N]==279L,
          m[in_trajectory & early_icu,.N]==323L, e[in_trajectory & early_icu,.N]==33L)
v <- c("age","male","sofa","lactate","nee_peak","icu_death","hosp_death")
summarize <- function(a,reference,group) {
  rbindlist(lapply(v,function(k) {
    x <- a[[k]][is.finite(a[[k]])]
    y <- reference[[k]][is.finite(reference[[k]])]
    binary <- k %chin% c("male","icu_death","hosp_death")
    sd_pool <- if(length(x)>1L && length(y)>1L) sqrt((var(x)+var(y))/2) else NA_real_
    q <- if(length(x)) quantile(x,c(.25,.5,.75),names=FALSE) else rep(NA_real_,3)
    data.table(database=a$database[1],group=group,variable=k,n=nrow(a),observed=length(x),
               missing=nrow(a)-length(x),median=if(binary) NA_real_ else q[2],
               q1=if(binary) NA_real_ else q[1],q3=if(binary) NA_real_ else q[3],
               count=if(binary && length(x)) sum(x) else NA_real_,
               percent=if(binary && length(x)) mean(x) else NA_real_,
               SMD=if(is.finite(sd_pool) && sd_pool>0) (mean(x)-mean(y))/sd_pool else NA_real_)
  }))
}
rows <- list(); early <- list(); distributions <- list()
for(a in list(m,e,h)) {
  a[, stage:=fcase(in_trajectory,"Included trajectory",default=reason)]
  ref0 <- a[in_trajectory==TRUE]
  groups <- list("Source shock"=a, "Included trajectory"=ref0,
    "Early ICU exit or proxy (any)"=a[early_icu==TRUE],
    "Early ICU exit or proxy (trajectory)"=a[in_trajectory==TRUE & early_icu==TRUE],
    "Duration/windows excluded"=a[stage=="Duration/windows"],
    "Non-early and duration/windows excluded"=a[stage=="Duration/windows" & early_icu==FALSE],
    "Retained at 24 h"=a[in_trajectory==TRUE & early_icu==FALSE])
  if(a$database[1]!="HiRID") {
    groups[["Early ICU death"]] <- a[early_typ=="Death"]
    groups[["Early live ICU exit"]] <- a[early_typ=="Live ICU exit"]
  } else {
    groups[["Retained 24 h with known ICU outcome"]] <- a[in_trajectory==TRUE & early_icu==FALSE & !is.na(icu_death)]
  }
  for(other in c("No ICU index","Assignment unavailable")) if(a[stage==other,.N]) groups[[other]] <- a[stage==other]
  rows[[a$database[1]]] <- rbindlist(lapply(names(groups),function(g) summarize(groups[[g]],ref0,g)))
  a[, exit_flag:=fcase(early_icu==TRUE,"Early or unmonitored",early_icu==FALSE,"Later or monitored",default="Unknown")]
  early[[a$database[1]]] <- a[,.(N=.N,ICU_known=sum(!is.na(icu_death)),ICU_deaths=sum(icu_death,na.rm=TRUE)),
                             by=.(database,stage,exit_flag,early_typ)]
}
pub(rbindlist(rows),"source_selection_profiles")
pub(rbindlist(early),"source_exclusion_overlap")
m0 <- pre("MIMIC")$raw
model <- readRDS("修改_1/R1-M1_新版液体激素Cox/private/models_and_imputations.rds")
selected <- unique(model$steroid$intervals$stay_id)
stopifnot(length(selected)==2040L,all(selected %in% m0$id))
em <- m[m0,on="id",.(id,age,male,sofa=i.sofa_non_cv,lactate=i.baseline_lactate,nee_peak,
    icu_death=i.icu_death,hosp_death=i.hosp_death,database)]
em[, eligible:=id %in% selected]
stopifnot(em[eligible==TRUE,sum(icu_death)]==570L,em[eligible==FALSE,sum(icu_death)]==553L)
pub(rbind(summarize(em[eligible==TRUE],em[eligible==TRUE],"eMAR included"),
          summarize(em[eligible==FALSE],em[eligible==TRUE],"eMAR excluded")),"MIMIC_eMAR_profiles")
