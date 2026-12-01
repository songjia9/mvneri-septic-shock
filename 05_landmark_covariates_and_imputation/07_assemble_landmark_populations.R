local({
  script_dir <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/scripts"
  sys.source(file.path(script_dir,"setup.R"),envir=environment())
  work <- file.path(private,"Figure_3_4")
  dir.create(work,mode="0700",showWarnings=FALSE)
  original <- "数据和代码/no_sapsii_adjustment_20261102/private"
  model_classes <- c("C4","C1","C2","C3","C5","C6")
  label <- function(data,db,id_col) {
    stopifnot(!anyNA(data[[id_col]]),!anyDuplicated(data[[id_col]]))
    lookup <- post[[db]]
    j <- match(data[[id_col]],lookup$id)
    d <- data[!is.na(j)]
    d[,trajectory_class:=factor(lookup$class[j[!is.na(j)]],levels=model_classes)]
    stopifnot(setequal(d$trajectory_class,model_classes))
    d
  }
  # MIMIC-IV: binary mortality uses every landmark patient with known status.
  # The hospital time-to-event panel separately applies the recorded validity flag.
  orig_m <- fread(file.path(original,"mimic/landmark_ng6_analysis.csv"))
  stopifnot(nrow(orig_m)==4547L,sum(orig_m$hosp_time_valid==1L)==4546L)
  m <- label(orig_m,"MIMIC-IV","stay_id")
  stopifnot(all(m$icu_death %in% 0:1),all(m$hosp_death %in% 0:1),
            all(m$icu_time_days>0),all(m[hosp_time_valid==1L,hosp_time_days>0]))
  fwrite(m,file.path(work,"MIMIC_landmark.csv"),na="")
  # eICU: restore pre-winsorization data and verified Charlson values.
  e <- fread(file.path(refresh,"eicu/landmark_covariates_976.csv"))[landmark_in_icu==1L]
  scores <- fread(file.path(original,"eicu/scores_before_winsorization.csv"))
  present <- fread(file.path(original,"eicu/landmark_cox_raw_925.csv"))
  stopifnot(nrow(e)==925L,nrow(scores)==925L,setequal(e$patientunitstayid,present$patientunitstayid),
            setequal(e$patientunitstayid,scores$patientunitstayid),!anyDuplicated(scores$patientunitstayid))
  setorder(e,patientunitstayid)
  e[, `:=`(charlson=scores$charlson[match(patientunitstayid,scores$patientunitstayid)],
    icu_time_days=(unitdischargeoffset-tv_offset-1440)/1440,
    hosp_time_days=(hospitaldischargeoffset-tv_offset-1440)/1440,
    gender=factor(fcase(gender=="Male","M",gender=="Female","F"),levels=c("F","M")))]
  stopifnot(!anyNA(e$gender),!anyNA(e$charlson),all(e$icu_death %in% 0:1),all(e$icu_time_days>0))
  e <- label(e,"eICU","patientunitstayid")
  ev <- e[!is.na(hospital_death)&hosp_time_days>0&hospital_time_conflict==0]
  stopifnot(nrow(e)==576L,sum(e$icu_death)==166L,nrow(ev)==560L,sum(ev$hospital_death)==205L)
  fwrite(e,file.path(work,"eICU_landmark.csv"),na="")
  # HiRID: calculate cut points in the trajectory cohort, then use known ICU outcomes.
  h <- fread(file.path(refresh,"inputs/hirid_validation_cohort_summary_1902.csv"),
             select=c("patientid","age","sex","sofa_non_cv","lactate_max","icu_death"))
  mh <- fread(file.path(refresh,"hirid/hirid_baseline_map_1902.csv"),select=c("patientid","map_mmhg"))
  stopifnot(nrow(h)==1902L,!anyDuplicated(mh$patientid),setequal(h$patientid,mh$patientid))
  h[,map_mmhg:=mh$map_mmhg[match(patientid,mh$patientid)]]
  setnames(h,"lactate_max","baseline_lactate")
  h <- label(h,"HiRID","patientid")
  stopifnot(nrow(h)==1877L,h[!is.na(icu_death),.N]==1842L,sum(h$icu_death,na.rm=TRUE)==349L)
  fwrite(h,file.path(work,"HiRID_trajectory.csv"),na="")
  pub(rbindlist(list(
    m[,.(database="MIMIC-IV",outcome="ICU mortality",n=.N,deaths=sum(icu_death))],
    m[,.(database="MIMIC-IV",outcome="Hospital mortality",n=.N,deaths=sum(hosp_death))],
    e[,.(database="eICU-CRD",outcome="ICU mortality",n=.N,deaths=sum(icu_death))],
    ev[,.(database="eICU-CRD",outcome="Hospital mortality",n=.N,deaths=sum(hospital_death))],
    h[!is.na(icu_death),.(database="HiRID",outcome="ICU mortality",n=.N,deaths=sum(icu_death))]
  )),"Figure_4_analysis_denominators")
  Sys.setenv(PYTHONPATH=normalizePath("数据和代码/septic_shock_mimiciv/landmark_ng6_v1_3/pydeps"))
  python <- path.expand("~/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3")
  log <- file.path(audit,"Figure_4_MIMIC_imputation_log.txt")
  stopifnot(system2(python,shQuote(file.path(script_dir,"Figure_4_mimic_impute.py")),
                    stdout=log,stderr=log)==0L)
  cat("FIGURES 3 AND 4 INPUTS READY\n")
})
