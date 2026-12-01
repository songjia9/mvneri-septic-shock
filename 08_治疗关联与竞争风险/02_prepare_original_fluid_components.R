# R1-M1: observed inputs only. Run from this delivery directory in RStudio.
options(warn=1)
Sys.setenv(TZ="UTC")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
indir <- "private/source"
read <- function(name) { p <- file.path(indir,name); if(endsWith(p,".gz")) fread(cmd=paste("/usr/bin/gzip -dc",shQuote(p))) else fread(p) }
audit <- function(d, name) fwrite(d, file.path("audit", name), na="")
sum0 <- function(x) sum(x, na.rm=TRUE)
time_min <- function(x) if (all(is.na(x))) as.POSIXct(NA_real_,origin="1970-01-01",tz="UTC") else min(x,na.rm=TRUE)
take <- function(query, name, fields=NULL) {
  d <- read(name)
  stopifnot(!anyDuplicated(d$stay_id), all(d$stay_id %in% query$stay_id))
  if (!is.null(fields)) d <- d[, ..fields]
  merge(query, d, by="stay_id", all.x=TRUE, sort=FALSE)
}
c0 <- read("cohort.csv")
stopifnot(nrow(c0)==4547, uniqueN(c0$stay_id)==4547, sum(c0$icu_death)==1123,
          setequal(c0$class,paste0("C",1:6)), all(c0$landmark_time==c0$tv+86400),
          all(c0$charlson_v8==c0$charlson | (is.na(c0$charlson_v8) & is.na(c0$charlson))))
cohort <- copy(c0)
for (name in c("sofa.csv","sofa_v8.csv","lactate.csv","map.csv","weight.csv")) cohort <- take(cohort, name)

# Product IDs from d_items; category alone is insufficient (e.g. KCl, Piggyback).
types <- list(
  isotonic=c(225158L,225828L,220953L,220954L,220955L,220956L,221208L),
  other_crystalloid=c(220949L,220950L,220951L,220952L,220958:220968,221014L,221017L,
     221212L,221213L,225159L,225161L,225823L,225825L,225827L,225941L,228140:228142,228341L),
  colloid=c(220861:220864,220975L,220977L,220979L,220980L,221000:221003,221195L,225174L,225795L,225796L)
)
products <- rbindlist(lapply(names(types),function(k) data.table(itemid=types[[k]], product=k)))
stopifnot(!anyDuplicated(products$itemid))
dd <- merge(products,read("input_dictionary_all.csv"),by="itemid",all.x=TRUE)
stopifnot(!anyNA(dd$label))
audit(dd,"product_dictionary.csv")

e <- read("inputevents.csv.gz")
stopifnot(all(e$stay_id %in% cohort$stay_id))
e[, source_row:=.I]
for (z in c("ordercategoryname","ordercategorydescription","ordercomponenttypedescription","statusdescription","amountuom","label")) {
  set(e, j=z, value=fcoalesce(trimws(e[[z]]),""))
}
e[, cat:=substr(ordercategoryname,1,2)]
e[, component_main:=ordercomponenttypedescription=="Main order parameter"]
e[, product:=products$product[match(itemid,products$itemid)]]
e[, vol_ml:=fcase(!is.finite(amount), NA_real_,tolower(amountuom)=="ml",amount,
                  tolower(amountuom)=="l",amount*1e3,default=NA_real_)]
e[, removed_status:=grepl("rewritten|cancel|not given|not started|error",statusdescription,ignore.case=TRUE)]
e[, n_sec:=as.numeric(endtime)-as.numeric(starttime)]
e[, point:=ordercategorydescription=="Bolus" & is.finite(n_sec) & between(n_sec,0,60)]
e[, valid_time:=point | (is.finite(n_sec)&n_sec>0)]
e[, valid_volume:=is.finite(vol_ml)&vol_ml>=0]
e[, duplicate:=duplicated(.SD),.SDcols=c("stay_id","itemid","orderid","linkorderid","starttime",
                                         "endtime","amount","amountuom","rate","rateuom",
                                         "ordercategoryname","ordercomponenttypedescription","statusdescription")]
e[, eligible_fluid_order:=!is.na(product) & cat %chin% c("02","03","04") & component_main]
e[, med_context:=cat %chin% c("01","05","08","10","12") |
                    (ordercomponenttypedescription=="Mixed solution")]
orders <- unique(e[!removed_status & med_context,.(stay_id,orderid)])
e[, linked_drug:=FALSE]
e[orders, on=.(stay_id,orderid), linked_drug:=TRUE]
# In a linked series only use temporally overlapping evidence; some IDs span bag changes.
candidates <- e[eligible_fluid_order & !linked_drug & !is.na(linkorderid) & linkorderid>0 &
                  !removed_status & !duplicate,
                .(stay_id,linkorderid,source_row, a=as.numeric(starttime),
                  b=pmax(as.numeric(endtime),as.numeric(starttime)+1))]
meds <- unique(e[!removed_status & med_context & !is.na(linkorderid) & linkorderid>0,
                 .(stay_id,linkorderid,a=as.numeric(starttime),b=pmax(as.numeric(endtime),as.numeric(starttime)+1))])
setkey(meds,stay_id,linkorderid,a,b)
over <- foverlaps(candidates,meds,nomatch=0L)
if(nrow(over)>0L) e[unique(over[a<i.b & b>i.a,source_row]),linked_drug:=TRUE]
e[, bucket:=fcase(
   removed_status, "rewritten_or_invalid_status",
   duplicate, "duplicate",
   cat=="12", "parenteral_nutrition",
   cat=="07", "blood_product",
   cat=="16", "unlocated_pre_admission_or_non_ICU",
   cat %chin% c("13","14","15","06","09","11"), "non_IV",
   itemid %in% c(227529,227528,227532,226401,226402,226403,227525,227536) |
     grepl("dialysis|irrigant|flush|citrate",label,ignore.case=TRUE), "circuit_flush_or_irrigation",
   linked_drug | med_context, "medication_order_or_carrier",
   eligible_fluid_order & product=="isotonic" & cat=="03" & ordercategorydescription=="Bolus",
      "resuscitation_crystalloid_bolus",
   eligible_fluid_order & product=="colloid" & ordercategorydescription=="Bolus",
      "resuscitation_colloid_bolus",
   eligible_fluid_order & product=="colloid", "standalone_colloid_purpose_uncertain",
   eligible_fluid_order & product=="isotonic", "standalone_isotonic_purpose_uncertain",
   eligible_fluid_order & product=="other_crystalloid", "other_standalone_IV_crystalloid",
   default="other_or_unspecified")]
e[, strict:=bucket %chin% c("resuscitation_crystalloid_bolus","resuscitation_colloid_bolus")]
e[, standalone:=strict | bucket %chin% c("standalone_colloid_purpose_uncertain",
                                         "standalone_isotonic_purpose_uncertain","other_standalone_IV_crystalloid")]
e[, expanded:=strict | bucket %chin% c("standalone_colloid_purpose_uncertain","standalone_isotonic_purpose_uncertain")]
stopifnot(!e[(strict | standalone) & (linked_drug | med_context | is.na(product) | cat=="12"),.N])
e[cohort,on=.(stay_id), `:=`(tv_s=as.numeric(i.tv),intime_s=as.numeric(i.intime),
                            landmark_s=as.numeric(i.landmark_time))]
e[, `:=`(start_s=as.numeric(starttime),end_s=as.numeric(endtime))]
allocate <- function(d, lo, hi) {
  hit_time <- is.finite(lo)&is.finite(hi)&hi>lo
  pre <- pmax(0,pmin(d$end_s,hi)-pmax(d$start_s,lo))
  hit <- hit_time & (pre>0 | (d$start_s>=lo & d$start_s<hi & (d$point | !d$valid_time)))
  n <- ifelse(d$point,1,pre/pmax(d$n_sec,1))
  list(overlaps=hit, ml=ifelse(!hit,0,ifelse(d$valid_time & d$valid_volume,d$vol_ml*n,NA_real_)))
}
pre <- allocate(e,pmax(e$intime_s,e$tv_s-21600),e$tv_s)
post <- allocate(e,pmax(e$intime_s,e$tv_s),e$landmark_s)
e[, `:=`(pre_ml=pre$ml,post_ml=post$ml,pre_hit=pre$overlaps,post_hit=post$overlaps)]
stopifnot(all(e$pre_ml+e$post_ml<=e$vol_ml+1e-6 | is.na(e$pre_ml+e$post_ml) | !e$valid_volume))
audit(e[,.(rows=.N,stays=uniqueN(stay_id),pre_overlap_rows=sum(pre_hit),post_overlap_rows=sum(post_hit),
             pre_ml=sum0(pre_ml),post_ml=sum0(post_ml)),by=bucket][order(bucket)],"fluid_disposition.csv")
audit(e[eligible_fluid_order | cat %chin% c("02","03","04"),
        .(n=.N,pre_overlap_rows=sum(pre_hit),post_overlap_rows=sum(post_hit),
          recorded_pre_ml=sum0(pre_ml),recorded_post_ml=sum0(post_ml)),
        by=.(itemid,label,product,cat,ordercategorydescription,ordercomponenttypedescription,bucket)][order(bucket,-n)],
      "fluid_item_order_decisions.csv")
fwrite(e[(eligible_fluid_order | standalone) & (pre_hit | post_hit)],
       "private/fluid_candidate_record_ledger.csv.gz",compress="gzip",na="")
a <- e[,.(pre_records=sum(pre_hit & !removed_status & !duplicate & cat!="16"),
           post_records=sum(post_hit & !removed_status & !duplicate & cat!="16"),
           pre_crystalloid_recorded_ml=sum0(pre_ml[standalone & product!="colloid"]),
           pre_colloid_recorded_ml=sum0(pre_ml[standalone & product=="colloid"]),
           pre_unquantifiable=sum(standalone & pre_hit & is.na(pre_ml)),
           post_resus_crystalloid_recorded_ml=sum0(post_ml[strict & product=="isotonic"]),
           post_resus_colloid_recorded_ml=sum0(post_ml[strict & product=="colloid"]),
           post_unquantifiable=sum(strict & post_hit & is.na(post_ml)),
           post_isotonic_uncertain_ml=sum0(post_ml[bucket=="standalone_isotonic_purpose_uncertain"]),
           post_colloid_uncertain_ml=sum0(post_ml[bucket=="standalone_colloid_purpose_uncertain"]),
           post_colloid5_uncertain_ml=sum0(post_ml[bucket=="standalone_colloid_purpose_uncertain" & itemid==220864L]),
           post_colloid25_uncertain_ml=sum0(post_ml[bucket=="standalone_colloid_purpose_uncertain" & itemid==220862L]),
           post_other_crystalloid_ml=sum0(post_ml[bucket=="other_standalone_IV_crystalloid"]),
           post_expanded_unquantifiable=sum(expanded & post_hit & is.na(post_ml))),
        by=stay_id]
x <- merge(cohort,a,by="stay_id",all.x=TRUE,sort=FALSE)
x[, `:=`(pre_icu_observed_hours=pmax(0,pmin(6,as.numeric(difftime(tv,intime,units="hours")))),
          post_icu_observed_hours=pmax(0,pmin(24,as.numeric(difftime(landmark_time,intime,units="hours")))))]
x[, `:=`(
  pre_fluid_coverage=fcase(pre_icu_observed_hours<6,"partial_ICU_window",
    is.na(pre_records) | pre_records==0,"no_ICU_intake_record",pre_unquantifiable>0,"unquantifiable_fluid",default="recorded_full_window"),
  post_fluid_coverage=fcase(post_icu_observed_hours<24,"partial_ICU_window",
    is.na(post_records) | post_records==0,"no_ICU_intake_record",post_unquantifiable>0,"unquantifiable_fluid",default="recorded_full_window")
)]
x[, pre6_independent_fluid_recorded_ml:=fifelse(!is.na(pre_records) & pre_records>0 & pre_unquantifiable==0,
                    pre_crystalloid_recorded_ml+pre_colloid_recorded_ml,NA_real_)]
x[, pre6_independent_fluid_ml:=fifelse(pre_fluid_coverage=="recorded_full_window",pre6_independent_fluid_recorded_ml,NA_real_)]
x[, post24_resus_bolus_ml:=fifelse(post_fluid_coverage=="recorded_full_window",
         post_resus_crystalloid_recorded_ml+post_resus_colloid_recorded_ml,NA_real_)]
x[, post24_resus_bolus_ml_per_kg:=post24_resus_bolus_ml/weight_kg]
x[, post24_expanded_independent_ml:=fifelse(post_fluid_coverage=="recorded_full_window" & post_expanded_unquantifiable==0,
   post24_resus_bolus_ml+post_isotonic_uncertain_ml+post_colloid_uncertain_ml,NA_real_)]
x[, post24_expanded_independent_ml_per_kg:=post24_expanded_independent_ml/weight_kg]

# Observed RRT, not a clinical indication. Stand-alone catheter/filter events are excluded.
rp <- read("rrt_procedures.csv")
rp[cohort,on=.(stay_id), `:=`(tv=i.tv,landmark_time=i.landmark_time)]
rp[, valid:=(is.na(statusdescription) | !grepl("rewritten|cancel|not given|not started|error",statusdescription,ignore.case=TRUE)) &
               !is.na(value) & value>0 & !is.na(starttime) & !is.na(endtime) & endtime>=starttime]
rp[, `:=`(within=valid & starttime<landmark_time & (endtime>tv | starttime>=tv),
          ongoing=valid & starttime<tv & endtime>tv,
          starts_within=valid & starttime>=tv & starttime<landmark_time)]
r <- rp[,.(rrt_first_procedure_start=time_min(starttime[valid]),
           rrt_first_procedure_start_in_window=time_min(starttime[starts_within]),
           rrt_procedure_active24=any(within),rrt_procedure_ongoing_at_tv=any(ongoing),
           rrt_crrt_procedure24=any(within & itemid %in% c(225802,225803,225809,225955)),
           rrt_ihd_procedure24=any(within & itemid==225441),
           rrt_pd_procedure24=any(within & itemid==225805)),by=stay_id]
rc <- read("rrt_chart.csv")
rc[cohort,on=.(stay_id),`:=`(tv=i.tv,landmark_time=i.landmark_time)]
rc[, inside:=charttime>=tv & charttime<landmark_time]
rr <- rc[,.(rrt_first_active_chart=time_min(charttime[dialysis_active==1L]),
          rrt_first_active_chart_in_window=time_min(charttime[dialysis_active==1L & inside]),
          rrt_active_chart24=any(dialysis_active==1L & inside,na.rm=TRUE),
          rrt_chart_present_not_active_only24=any(dialysis_active==0L & inside,na.rm=TRUE) &&
                                              !any(dialysis_active==1L & inside,na.rm=TRUE),
          rrt_crrt_active_chart24=any(dialysis_active==1L & inside & (source=="crrt_system_active" |
                       grepl("CRRT|CVVH|SCUF",dialysis_type,ignore.case=TRUE)),na.rm=TRUE),
          rrt_ihd_active_chart24=any(dialysis_active==1L & inside & dialysis_type=="IHD",na.rm=TRUE),
          rrt_pd_active_chart24=any(dialysis_active==1L & inside & dialysis_type=="Peritoneal",na.rm=TRUE)),by=stay_id]
x <- merge(merge(x,r,by="stay_id",all.x=TRUE),rr,by="stay_id",all.x=TRUE)
for (v in grep("^rrt_",names(x),value=TRUE)){
  if (is.logical(x[[v]])) set(x,j=v,value=fcoalesce(x[[v]],FALSE))
}
x[, `:=`(rrt_24h_observed=rrt_procedure_active24 | rrt_active_chart24,
          rrt_prior_evidence=(!is.na(rrt_first_procedure_start)&rrt_first_procedure_start<tv) |
            (!is.na(rrt_first_active_chart)&rrt_first_active_chart<tv))]
x[, rrt_24h_timing:=fcase(
  rrt_procedure_ongoing_at_tv, "started_before_tv_and_overlapped",
  !is.na(rrt_first_procedure_start_in_window)&!rrt_prior_evidence &
      (is.na(rrt_first_active_chart_in_window)|rrt_first_active_chart_in_window>=rrt_first_procedure_start_in_window),
      "first_documented_procedure_started_in_window",
  rrt_24h_observed & rrt_prior_evidence,"active_in_window_prior_evidence_continuity_unknown",
  rrt_24h_observed,"active_in_window_exact_start_unknown",
  rrt_chart_present_not_active_only24,"present_but_not_confirmed_active",
  default="no_active_record")]
audit(x[,.(n=.N, deaths=sum(icu_death)),by=.(rrt_24h_timing,rrt_24h_observed)][order(-n)],"rrt_timing.csv")
audit(rp[,.(n=.N,n_valid=sum(valid),n_within=sum(within),n_ongoing=sum(ongoing)),by=.(itemid,label,statusdescription)],"rrt_procedure_audit.csv")

# Validations against the frozen cohort and the timing / unit contracts.
stopifnot(nrow(x)==4547L,uniqueN(x$stay_id)==4547L,sum(x$icu_death)==1123L,
          all(x[!is.na(baseline_sofa_time), baseline_sofa_time<=tv & baseline_sofa_time>=tv-86400]),
          all(x[!is.na(baseline_lactate_time), baseline_lactate_time<=tv & baseline_lactate_time>=tv-86400]),
          all(x[!is.na(baseline_map_time), baseline_map_time<=tv & baseline_map_time>=tv-86400]),
          all(x[!is.na(weight_time),weight_time<=tv & between(weight_kg,20,300)]),
          all(x[!is.na(baseline_sofa), baseline_sofa==sofa_respiratory+sofa_coagulation+sofa_liver+
                                  sofa_cardiovascular+sofa_cns+sofa_renal & between(baseline_sofa,0,24)]),
          all(x[!is.na(post24_resus_bolus_ml_per_kg),abs(post24_resus_bolus_ml_per_kg*weight_kg-post24_resus_bolus_ml)<1e-7]),
          all(x[!is.na(pre6_independent_fluid_ml),pre_icu_observed_hours==6]),
          all(x[!is.na(post24_resus_bolus_ml),post_icu_observed_hours==24]),
          all(x[rrt_procedure_ongoing_at_tv==TRUE,rrt_24h_observed]),
          setequal(x$class,cohort$class), !any(grepl("infection|fluid_balance",names(x),ignore.case=TRUE)))
cls <- x[,.(n=.N,icu_deaths=sum(icu_death),post_fluid_ml_n=sum(!is.na(post24_resus_bolus_ml)),
           post_bolus_positive=sum(post24_resus_bolus_ml>0,na.rm=TRUE),
           post_bolus_ml_per_kg_n=sum(!is.na(post24_resus_bolus_ml_per_kg)),
           pre6_complete_n=sum(!is.na(pre6_independent_fluid_ml)),
           pre6_observed_amount_n=sum(!is.na(pre6_independent_fluid_recorded_ml)),
           rrt_n=sum(rrt_24h_observed)),by=class][order(class)]
audit(cls,"cohort_by_class.csv")
audit(x[,.(n=.N,icu_deaths=sum(icu_death)),by=.(pre_fluid_coverage)][order(-n)],"pre6_coverage.csv")
audit(x[,.(n=.N,icu_deaths=sum(icu_death)),by=.(post_fluid_coverage)][order(-n)],"post24_coverage.csv")
numeric_cols <- c("age","baseline_sofa","baseline_lactate","charlson","baseline_map","weight_kg",
    "pre_icu_observed_hours","pre6_independent_fluid_ml","pre6_independent_fluid_recorded_ml",
    "post24_resus_bolus_ml","post24_resus_bolus_ml_per_kg","post24_expanded_independent_ml","post24_expanded_independent_ml_per_kg",
    "post_isotonic_uncertain_ml","post_colloid_uncertain_ml","post_colloid5_uncertain_ml","post_colloid25_uncertain_ml")
vars <- rbindlist(lapply(numeric_cols,function(v){
  u <- x[[v]]; q <- unname(quantile(u,c(.25,.5,.75,.99),na.rm=TRUE))
  data.table(field=v,available=sum(!is.na(u)),missing=sum(is.na(u)),missing_pct=100*mean(is.na(u)),
             zeros=sum(u==0,na.rm=TRUE),q1=q[1],median=q[2],q3=q[3],p99=q[4],max=max(u,na.rm=TRUE))
}))
audit(vars,"field_availability.csv")
audit(x[,.(gender_missing=sum(is.na(gender)|gender==""),
           lactate_result_stored_after_tv=sum(baseline_lactate_storetime>tv,na.rm=TRUE),
           weight_stored_after_tv=sum(weight_storetime>tv,na.rm=TRUE),
           post_colloid_strict_positive=sum(post_resus_colloid_recorded_ml>0,na.rm=TRUE),
           post_colloid_standalone_positive=sum(post_colloid_uncertain_ml>0,na.rm=TRUE),
           post_5pct_albumin_standalone_positive=sum(post_colloid5_uncertain_ml>0,na.rm=TRUE),
           post_25pct_albumin_standalone_positive=sum(post_colloid25_uncertain_ml>0,na.rm=TRUE),
           rrt_crrt_positive=sum(rrt_crrt_procedure24 | rrt_crrt_active_chart24),
           rrt_ihd_positive=sum(rrt_ihd_procedure24 | rrt_ihd_active_chart24),
           rrt_pd_positive=sum(rrt_pd_procedure24 | rrt_pd_active_chart24),
           rrt_any_positive=sum(rrt_24h_observed))],"additional_quality.csv")
fwrite(x[order(stay_id)],"private/R1-M1_patient_level_4547.csv.gz",compress="gzip",na="")
saveRDS(x[order(stay_id)],"private/R1-M1_patient_level_4547.rds",compress="gzip")
writeLines(c(paste("RSTUDIO",Sys.getenv("RSTUDIO",unset="0")),
             paste("RStudio API",requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable()),
             capture.output(sessionInfo())), "audit/R_execution.txt")
writeLines("R1-M1 extraction and checks passed", "audit/PASSED.txt")
