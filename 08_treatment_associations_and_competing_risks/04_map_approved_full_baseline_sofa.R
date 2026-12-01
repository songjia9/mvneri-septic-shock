Sys.setenv(TZ="UTC")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
p <- readRDS("../R1-M1_液体协变量更新_v3/private/R1-M1_patient_level_4547_fluid_v3.rds")
s <- fread("../../数据和代码/treatment_response_exploration_20261104/run_v0_2/inputs/baseline_sofa_full.csv")
stopifnot(nrow(p)==4547L,!anyDuplicated(p$stay_id),!anyDuplicated(s$stay_id),all(p$stay_id %in% s$stay_id))
s <- s[match(p$stay_id,s$stay_id)]
stopifnot(identical(s$stay_id,p$stay_id),
          identical(as.numeric(s$baseline_sofa_full),as.numeric(p$baseline_sofa_v8)),
          identical(as.numeric(s$sofa_time),as.numeric(p$baseline_sofa_time_v8)))
fields <- c(baseline_sofa="baseline_sofa_full",baseline_sofa_time="sofa_time",
            sofa_respiratory="respiration_24hours",sofa_coagulation="coagulation_24hours",
            sofa_liver="liver_24hours",sofa_cardiovascular="cardiovascular_24hours",
            sofa_cns="cns_24hours",sofa_renal="renal_24hours",sofa_observed_organs="observed_organs")
q <- copy(p)
for (col in names(fields)) set(q,j=col,value=s[[fields[[col]]]])
unchanged <- setdiff(names(p),names(fields))
stopifnot(identical(names(p),names(q)),identical(p[,..unchanged],q[,..unchanged]),
          sum(!is.na(q$baseline_sofa))==4453L,
          q[!is.na(baseline_sofa) & !is.na(post24_iv_fluid_transfusion_ml_per_kg),.N]==4215L,
          all(q[!is.na(baseline_sofa),between(baseline_sofa_time,tv-86400,tv+3600)]),
          all(q[!is.na(baseline_sofa),baseline_sofa==
                sofa_respiratory+sofa_coagulation+sofa_liver+sofa_cardiovascular+sofa_cns+sofa_renal]))
fwrite(q,"private/R1-M1_patient_level_4547_fluid_v4.csv.gz",compress="gzip",na="")
saveRDS(q,"private/R1-M1_patient_level_4547_fluid_v4.rds",compress="gzip")
fwrite(q[,.(patients=.N,icu_deaths=sum(icu_death),baseline_sofa_n=sum(!is.na(baseline_sofa)),
             baseline_lactate_n=sum(!is.na(baseline_lactate)),fluid_ml_per_kg_n=sum(!is.na(post24_iv_fluid_transfusion_ml_per_kg)),
             pre6_n=sum(!is.na(pre6_independent_fluid_ml)),unchanged_columns=length(unchanged))],"audit/verified_counts.csv")
writeLines(c(paste("RSTUDIO",Sys.getenv("RSTUDIO",unset="0")),capture.output(sessionInfo())),"audit/R_execution.txt")
writeLines("All V8 SOFA identity and unchanged-column checks passed.","audit/PASSED.txt")
