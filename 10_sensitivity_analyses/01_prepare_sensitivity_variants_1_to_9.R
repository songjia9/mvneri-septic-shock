local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(2L)
  out <- "修改_1/R1-M2_新版十项敏感性分析"
  root <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  hourly_root <- "修改_1/R1-M2_mVNERi三库重算/private"
  stage12 <- "数据和代码/septic_shock_mimiciv/stage12_sensitivity_v1"
  cohort <- fread(file.path(root,"private/MIMIC-IV_cohort.csv"))
  long <- fread(file.path(root,"private/MIMIC-IV_LCMM_input.csv"),select=c("id","t","value","y"))
  h <- fread(file.path(hourly_root,"MIMIC-IV_hourly.csv"))[id %in% cohort$id]
  h[, t := hour %/% 2L + 1L]
  land <- fread(file.path(root,"V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"))
  posterior <- fread(file.path(root,"private/MIMIC-IV_posterior.csv"))
  stopifnot(nrow(cohort)==4863L,nrow(land)==4540L,nrow(h)==4863L*24L,
            !anyDuplicated(h,by=c("id","hour")),setequal(posterior$id,cohort$id))
  aggregate_hours <- function(x,field,fun=median) {
    d <- x[is.finite(get(field)) & get(field)>0,.(value=fun(get(field))),keyby=.(id,t)]
    d[, y := log10(value+.1)]
    d
  }
  reconstructed <- aggregate_hours(h,"mVNERi")
  stopifnot(nrow(reconstructed)==nrow(long),all(abs(reconstructed[long,on=.(id,t),value-i.value])<1e-10))
  duration <- fread(file.path(stage12,"audit/duration_coverage_by_stay.csv"),select=c("stay_id","gap60_first","tv"))
  early <- fread(file.path(stage12,"audit/shock_time_audit.csv"),select=c("stay_id","shock_from_icu_h"))
  stopifnot(!anyDuplicated(duration$stay_id),!anyDuplicated(early$stay_id),
            all(cohort$id %in% duration$stay_id),all(land$stay_id %in% early$stay_id),
            identical(land$tv,duration$tv[match(land$stay_id,duration$stay_id)]))
  long_ids <- duration[stay_id %in% cohort$id & gap60_first>24,stay_id]
  early_ids <- early[stay_id %in% land$stay_id & is.finite(shock_from_icu_h) & shock_from_icu_h<=48,stay_id]
  certain_ids <- posterior[id %in% land$stay_id & maximum_posterior>=.8,id]
  ge10_ids <- cohort[n_on_windows>=10,id]

  p99 <- unname(quantile(h$mVNERi,.99,na.rm=TRUE,type=7))
  h[, capped := pmin(mVNERi,p99)]
  inputs <- list(minimum=aggregate_hours(h,"mVNERi",min),winsor99=aggregate_hours(h,"capped"),
                 long24=long[id %in% long_ids],early48=long[id %in% early_ids],
                 posterior_ge_08=long[id %in% certain_ids],ge10=long[id %in% ge10_ids])
  fwrite(h[is.finite(mVNERi),.(p99=p99,hours=.N,capped_hours=sum(mVNERi>p99),
                               affected_patients=uniqueN(id[mVNERi>p99]))],
         file.path(out,"results/hourly_p99_threshold.csv"))

  # Reuse the exact MIMIC rate normalization and interval trimming used in the revised primary index.
  paired <- "修改_1/R1-M2_输注时长配对审核"
  sql <- readLines(file.path(paired,"mimic.sql"))
  end <- grep("^CREATE TEMP TABLE j AS",sql)-1L
  temp <- tempfile(tmpdir=file.path(out,"private"))
  stopifnot(dir.create(temp,mode="0700"))
  on.exit(unlink(temp,recursive=TRUE))
  segment_file <- file.path(temp,"segments.csv")
  sql_file <- file.path(temp,"segments.sql")
  writeLines(c(".bail on",sql[seq_len(end)],
    sprintf("COPY (SELECT * FROM p WHERE e>s) TO '%s' (HEADER);",segment_file)),sql_file)
  stopifnot(system2("/opt/homebrew/bin/duckdb",c("-readonly","/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db",
                                                "-f",shQuote(sql_file)))==0L)
  segments <- fread(segment_file)[stay_id %in% cohort$id]
  original <- fread(file.path(paired,"private/mimic_hours.csv"),select=c("stay_id","hour","active_sec","integrated"))
  accepted <- h[is.finite(mVNERi)&nee_eff>0,.(id,hour,dap_use,hr_use,nee_eff)]
  active <- original[accepted,on=.(stay_id=id,hour),nomatch=0L]
  stopifnot(nrow(active)==nrow(accepted),all(abs(active$integrated/active$active_sec-active$nee_eff)<1e-8))
  pres <- segments[is.finite(r)&r>0&unknown_end==FALSE&
                    !tolower(fcoalesce(status,"")) %chin% c("bolus","rewritten"),
                  .(dose=sum((e-s)*r),phe=sum((e-s)*r*(drug=="PHE")),
                    ang2=sum((e-s)*r*(drug=="ANG2"))),by=.(stay_id,hour)]
  active <- pres[active,on=.(stay_id,hour)]
  stopifnot(all(abs(active$dose-active$integrated)<1e-7))
  active[, alternate_nee:=(dose-.4*phe-.75*ang2)/active_sec]
  stopifnot(all(active$alternate_nee>0 & is.finite(active$alternate_nee)))
  h[, kotani := fifelse(nee_eff==0,mVNERi,NA_real_)]
  h[active,on=.(id=stay_id,hour),kotani:=dap_use/((i.alternate_nee+.01)*hr_use)]
  stopifnot(identical(is.finite(h$kotani),is.finite(h$mVNERi)))
  inputs$kotani7 <- aggregate_hours(h,"kotani")
  fwrite(active[,.(active_hours=.N,phe_hours=sum(phe>0),ang2_hours=sum(ang2>0),
                   changed=sum(abs(alternate_nee-nee_eff)>1e-10))],file.path(out,"audit/Kotani_hourly_audit.csv"))

  # NE-only uses the union of valid NE infusion time and the same-time vital signs.
  iv <- segments[drug=="NE" & is.finite(r) & r>0 & unknown_end==FALSE &
                   !tolower(fcoalesce(status,"")) %chin% c("bolus","rewritten")]
  setorder(iv,stay_id,hour,s,e)
  iv[, previous := shift(cummax(e),fill=-Inf),by=.(stay_id,hour)]
  quantified <- iv[,.(active=sum(pmax(0,e-pmax(s,previous))),dose=sum((e-s)*r),
                      overlap=any(s+.001<previous)),by=.(stay_id,hour)]
  incomplete <- segments[drug=="NE" & (unknown_end==TRUE | !is.finite(r) |
                     tolower(fcoalesce(status,"")) %chin% c("bolus","rewritten")),.(stay_id,hour)]
  quantified <- quantified[overlap==FALSE][!incomplete,on=.(stay_id,hour)]
  vital <- fread(file.path(hourly_root,"mimic_vitals.csv"))[stay_id %in% cohort$id & is.finite(valuenum)]
  vital[, hour:=as.integer(sec%/%3600)]
  con <- iv[vital,on=.(stay_id,hour,s<=sec,e>sec),nomatch=0L,allow.cartesian=TRUE,
            .(stay_id=i.stay_id,hour=i.hour,sec=i.sec,itemid=i.itemid,valuenum=i.valuenum)]
  con <- unique(con)
  con <- con[,.(dap=if(any(itemid %in% c(220051L,225310L))) median(valuenum[itemid %in% c(220051L,225310L)]) else
                 median(valuenum[itemid==220180L]),hr=median(valuenum[itemid==220045L])),by=.(stay_id,hour)]
  nh <- quantified[con,on=.(stay_id,hour),nomatch=0L][between(dap,20,120)&between(hr,30,200)]
  nh[, `:=`(id=stay_id,t=hour%/%2L+1L,classic=dap/(dose/active*hr))]
  classic <- aggregate_hours(nh,"classic")
  classic_ids <- classic[,.N,by=id][N>=6,id]
  inputs$classic_vneri <- classic[id %in% classic_ids]

  order <- c("minimum","winsor99","long24","classic_vneri","early48","posterior_ge_08","ge10","kotani7")
  inputs <- inputs[order]
  source_n <- c(nrow(cohort),nrow(cohort),nrow(cohort),nrow(cohort),nrow(land),nrow(land),nrow(cohort),nrow(cohort))
  flow <- rbindlist(lapply(seq_along(inputs),function(i){
    x <- inputs[[i]]
    stopifnot(!anyDuplicated(x,by=c("id","t")),all(is.finite(x$y)),!anyNA(x$id),
              all(abs(log10(x$value+.1)-x$y)<1e-8),all(x$id%in%cohort$id))
    fwrite(x,file.path(out,"private",paste0(names(inputs)[i],"_long.csv")))
    data.table(analysis=names(inputs)[i],source=source_n[i],trajectory=uniqueN(x$id),
               landmark=uniqueN(x[id %in% land$stay_id,id]),windows=nrow(x))
  }))
  fwrite(flow,file.path(out,"results/analysis_populations_refits.csv"))
  print(flow)
  writeLines("RStudio: verified revised hourly aggregation, cohort rules, and seven-agent dose conversion.",
             file.path(out,"audit/preparation_complete.txt"))
})
