stopifnot(Sys.getenv("RSTUDIO") == "1")
library(data.table)
setDTthreads(4L)
out <- "修改_1/R1-M2_三库新版入选"
priv <- file.path(out, "private")
base <- "数据和代码"
read_private <- function(name) fread(file.path(priv, paste0(name, ".csv")))
timestamp <- function(x) as.numeric(as.POSIXct(x, tz="UTC", format="%Y-%m-%d %H:%M:%OS"))
write_public <- function(x, name) fwrite(x, file.path(out, paste0(name, ".csv")), bom=TRUE, na="")
write_private <- function(x, run, name) fwrite(x, file.path(priv, paste0(run, "_", name, ".csv")), na="")

# Time runs are computed from positive administration intervals independently of vital signs.
longest_admin <- function(a) {
  setorder(a, id, s, en)
  a[, run := cumsum(s > shift(cummax(en), fill=-Inf) + .001), by=id]
  a[, .(seconds=max(en)-min(s)), by=.(id,run)][, .(longest_sec=max(seconds)), by=id]
}
time_clip <- function(iv, meta) {
  x <- meta[, .(id, exit_sec)][iv, on="id", nomatch=0L]
  x[, `:=`(s=pmax(s,0), en=pmin(en,86400,exit_sec))]
  x[is.finite(s) & is.finite(en) & en>s][, exit_sec:=NULL]
}
care_cutoff <- function(codes) {
  codes[order(sec), {
    before <- .SD[sec<0]
    after <- sec[sec>=0 & v=="comfort measures only"]
    cmo <- if (nrow(before) && all(before[sec==max(sec),v]=="comfort measures only")) {
      0
    } else if (length(after)) min(after) else NA_real_
    .(cmo=cmo)
  }, by=id]
}

# The shared hourly interval integration and terminal rules are the previous
# verified implementations. Screening below occurs before off-drug assignment.
prior <- parse("修改_1/R1-M2_mVNERi三库重算/recalculate.R", encoding="UTF-8")
for (expr in prior) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% c("sweep", "merge_stop", "safe")) {
    eval(expr)
  }
}
stopifnot(is.function(sweep), is.function(merge_stop), is.function(safe))
summary_rows <- list()
run_screen <- function(run, meta, iv, vit, stop, cmo, v8_ids, source_count, death_known, is_hi=FALSE) {
  stopifnot(!anyDuplicated(meta$id), !anyNA(meta$id),
            all(meta$exit_sec>=0 & meta$exit_sec<=86400), all(meta$score_sec<=meta$exit_sec))
  iv <- unique(time_clip(iv, meta))
  longest <- longest_admin(iv[admin==TRUE, .(id,s,en)])
  grid <- meta[, .(hour=0:23, source=first(source), exit_sec=first(score_sec)), by=id]
  grid[, obs_sec:=pmax(0,pmin(3600,exit_sec-hour*3600))]
  hourly <- sweep(iv[, .(id,s,en,channel,rate,type)], grid, vit)
  hourly[, on:=is.finite(nee_on) & nee_on>0 & is.finite(dap) & between(dap,20,120) &
           is.finite(hr) & between(hr,30,200)]
  on_windows <- hourly[on==TRUE, .(on_windows=uniqueN(hour%/%2L)), by=id]
  persons <- longest[meta, on="id"]
  persons <- on_windows[persons, on="id"]
  persons[, `:=`(longest_sec=fcoalesce(longest_sec,0), on_windows=fcoalesce(on_windows,0L),
                 v8_included=id %in% v8_ids)]
  persons[, `:=`(pass_12h=longest_sec>=43200-.001, pass_6_on=on_windows>=6L)]
  persons[, eligible:=pass_12h & pass_6_on]
  ids <- persons[eligible==TRUE,id]
  stopifnot(length(ids)>0, all(persons$on_windows<=12L))
  write_private(persons, run, "eligibility")

  z <- hourly[id %in% ids]
  cutoff <- merge(persons[id %in% ids, .(id,death)], cmo, by="id", all.x=TRUE)
  cutoff[, status_rows:=as.integer(is.finite(cmo))]
  z <- merge_stop(z, cutoff, stop, death_known, is_hi=is_hi)
  off_grid <- z[candidate_zero==TRUE & excluded_cmo==FALSE, .(id,hour,zero_limit)]
  v <- vit[is.finite(val) & sec>=0 & sec<86400,
           .(id, sec, item, val=as.numeric(val), hour=as.integer(sec%/%3600))]
  off <- v[off_grid, on=.(id,hour), nomatch=0L, allow.cartesian=TRUE][sec<zero_limit,
      .(dap_off=if (any(item=="art")) median(val[item=="art"]) else median(val[item=="nip"]),
        hr_off=median(val[item=="hr"])), by=.(id,hour)]
  z <- off[z, on=.(id,hour)]
  z[, off:=candidate_zero & !excluded_cmo & !excluded_death6h &
      is.finite(dap_off) & between(dap_off,20,120) & is.finite(hr_off) & between(hr_off,30,200)]
  z[, value:=fcase(on,dap/((nee_on+.01)*hr),off,dap_off/(.01*hr_off),default=NA_real_)]
  stopifnot(all(is.finite(z$value)==(z$on | z$off)), all(!z$on | !z$off),
            all(z$value>0 & z$value<=400+1e-9, na.rm=TRUE))
  w <- z[, .(value=safe(value), n_on=sum(on), n_off=sum(off)), by=.(id,t=hour%/%2L+1L,source)]
  w[, y:=log10(value+.1)]
  setorder(w,id,t)
  check_on <- w[, .(on_windows_check=sum(n_on>0)), by=id]
  stopifnot(nrow(w)==length(ids)*12L,
            identical(sort(unique(w[is.finite(y),id])),sort(ids)),
            all(check_on[persons[eligible==TRUE],on="id",on_windows_check==on_windows]))
  write_private(w, run, "windows")
  write_private(w[is.finite(y), .(id,t,value,y,source,n_on,n_off)], run, "LCMM_input")
  summary_rows[[run]] <<- persons[, .(
    run=run, shock_n=source_count, indexed_n=.N, no_index=source_count-.N,
    twelve_hour_n=sum(pass_12h), six_on_windows_n=sum(pass_6_on),
    fail_12h=sum(!pass_12h), fail_windows_after_12h=sum(pass_12h & !pass_6_on),
    included=sum(eligible), previously_included=sum(v8_included),
    retained_v8=sum(v8_included & eligible), newly_included=sum(!v8_included & eligible),
    lost_v8=sum(v8_included & !eligible),
    valid_windows=w[is.finite(y),.N], on_only=w[n_on>0 & n_off==0,.N],
    off_only=w[n_off>0 & n_on==0,.N], mixed=w[n_on>0 & n_off>0,.N],
    patients_with_off=w[n_off>0,uniqueN(id)],
    cmo_excluded_hours=sum(z$excluded_cmo), near_death_excluded_hours=sum(z$excluded_death6h))]
  cat(run, ": ", length(ids), " eligible\n", sep="")
  flush.console()
  invisible(persons)
}

refresh <- file.path(base,"model4871_refresh_20261018")
M <- read_private("mimic_source")
setnames(M,"stay_id","id")
M[, `:=`(exit_sec=pmax(0,pmin(86400,timestamp(obs_end)-timestamp(tv))),
          death=timestamp(icu_death_time)-timestamp(tv), source="inputevents")]
M[, score_sec:=exit_sec]
stopifnot(nrow(M)==7795L, !anyNA(M$exit_sec))
mi <- read_private("mimic_intervals")
setnames(mi,"stay_id","id")
mi[, invalid_status:=tolower(fcoalesce(status,"")) %chin% c("bolus","rewritten")]
mi <- M[, .(id,exit_sec)][mi, on="id"]
mi <- mi[s<exit_sec & (is.na(en) | en>0)]
mi[, end_for_support:=pmin(exit_sec,fcoalesce(en,exit_sec))]
mi[, is_positive:=is.finite(r) & r>0 & is.finite(en) & !invalid_status]
mv <- read_private("mimic_vitals")
setnames(mv,c("stay_id","itemid","valuenum"),c("id","item","val"))
mv[, item:=fcase(item==220045L,"hr",item==220180L,"nip",default="art")]
mc <- read_private("mimic_code")
setnames(mc,"stay_id","id")
ms <- mi[end_for_support>pmax(s,0),{
  last <- max(end_for_support)
  end_confirmed <- any(is_positive & end_for_support>=last-1e-5 &
     tolower(status) %chin% c("stopped","finishedrunning"))
  .(stop_sec=if (end_confirmed && last<first(exit_sec)-1e-5) round(last,5) else NA_real_,
    last_evidence_hour=as.integer((last-.0001)%/%3600))
},by=id]
mi <- mi[, .(id,s,en=end_for_support,channel=drug,rate=r,
             admin=is.finite(en) & raw_rate>0 & !invalid_status,
             type=fifelse(is_positive,"pos","unknown"))]
original_m <- fread(file.path(refresh,"inputs/posterior_ng6_4871.csv"),select="stay_id")$stay_id
m_result <- run_screen("MIMIC-IV", M, mi, mv, ms, care_cutoff(mc), original_m, 7795L, TRUE)

eb <- file.path(base,"eicu_external_validation/orders_2237_shock72_io_external_ng6")
E <- fread(file.path(eb,"outcomes_index.csv"),
           select=c("patientunitstayid","tv_offset","unitdischargeoffset","icu_death","shock_inclusion_basis"))
setnames(E,"patientunitstayid","id")
E[, `:=`(exit_sec=pmax(0,pmin(86400,(unitdischargeoffset-tv_offset)*60)),
          death=fifelse(icu_death==1L,(unitdischargeoffset-tv_offset)*60,NA_real_),
          source="infusionDrug")]
E[, score_sec:=exit_sec]
stopifnot(nrow(E)==2235L, nrow(fread(file.path(eb,"source_shock_2237.csv"),select=1L))==2237L)
ed <- read_private("eicu_doses")
setnames(ed,c("patientunitstayid","drug_class"),c("id","channel"))
ed <- ed[mn<1440]
ed[, `:=`(state=fcase(conflict,"unknown",dose_status=="stop","stop",
             is.finite(rate_std)&rate_std>0,"pos",default="unknown"),
          positive_evidence=!conflict & dose_status!="stop" & (raw_rate>0 | ml_rate>0))]
ed <- ed[, .(state=if (all(state=="pos") && uniqueN(rate_std)==1L) "pos" else
                       if (all(state=="stop")) "stop" else "unknown",
             positive_evidence=all(positive_evidence %in% TRUE),
             rate=if (all(state=="pos") && uniqueN(rate_std)==1L) first(rate_std) else NA_real_),
         by=.(id,channel,mn)]
setorder(ed,id,channel,mn)
ed[, after:=shift(mn,type="lead"), by=.(id,channel)]
ed[, rate:=rate*fcase(channel=="PHE",.1,channel=="DOP",.01,channel=="VASO",2.5,default=1)]
es_chan <- ed[, if(any(state!="stop")) .(last_state=last(state),end_min=last(mn)) else NULL,by=.(id,channel)]
es <- es_chan[, .(stop_sec=if (all(last_state=="stop")) max(end_min)*60 else NA_real_),by=id]
es <- ed[mn>=0 & state!="stop",.(last_evidence_hour=max(mn%/%60)),by=id][es,on="id"]
ev0 <- read_private("eicu_vitals")
ev1 <- read_private("eicu_nip")
ev <- rbind(melt(ev0,id.vars=c("patientunitstayid","mn"),variable.name="item",value.name="val"),
            ev1[,.(patientunitstayid,mn,item="nip",val=nip)])
setnames(ev,"patientunitstayid","id")
ev[, sec:=mn*60]
ec <- read_private("eicu_code")
setnames(ec,"patientunitstayid","id")
original_e <- fread(file.path(refresh,"eicu/trajectory_eligible.csv"),select="patientunitstayid")$patientunitstayid
strict <- ed[state!="stop", .(id,channel,s=mn*60,en=fcoalesce(after*60,86400),
           rate,admin=positive_evidence & is.finite(after) & after-mn<=120,
           type=fifelse(state=="pos" & is.finite(after) & after-mn<=120,"pos","unknown"))]
e_strict <- run_screen("eICU-strict", E, strict, ev, es, care_cutoff(ec), original_e, 2237L, TRUE)
locf <- ed[state!="stop", .(id,channel,s=mn*60,
           en=pmin(fcoalesce(after*60,86400),(mn+120)*60),
           rate,admin=positive_evidence & (state=="pos" | (is.finite(after) & after-mn<=120)),
           type=fifelse(state=="pos","pos","unknown"))]
e_locf <- run_screen("eICU-120min", E, locf, ev, es, care_cutoff(ec), original_e, 2237L, TRUE)
write_public(rbindlist(list(
  e_strict[, .(n=.N, pass_duration=sum(pass_12h), pass_windows=sum(pass_6_on), included=sum(eligible)), by=shock_inclusion_basis][, rule:="strict"],
  e_locf[, .(n=.N, pass_duration=sum(pass_12h), pass_windows=sum(pass_6_on), included=sum(eligible)), by=shock_inclusion_basis][, rule:="120 min"])),
  "eICU_按来源路径的筛选")

H <- fread(file.path(base,"hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv"),select=c("patientid","tv_datetime"))
setnames(H,"patientid","id")
hw <- fread(file.path(base,"hirid_q3_v1_3_parts_abc/hirid_q3_weight.csv"),select=c("patientid","weight_kg"))
setnames(hw,"patientid","id")
H <- hw[H,on="id"]
H[, `:=`(exit_sec=86400,source="pharma",death=NA_real_)]
stopifnot(nrow(H)==4746L, !anyDuplicated(H$id), !anyNA(H$tv_datetime))
hrates <- file.path(base,"hirid_q2_v1_3_exclude_1000462/hirid_q2_pressor_rates.csv")
hi <- fread(hrates,select=c("patientid","pharmaid","infusionid","drug","interval_start",
                            "interval_end","minutes","rate_per_min","rate_status"))
setnames(hi,"patientid","id")
hi <- H[,.(id,tv_datetime,weight_kg)][hi,on="id",nomatch=0L]
hi[, `:=`(s=timestamp(interval_start)-timestamp(tv_datetime),en=timestamp(interval_end)-timestamp(tv_datetime))]
hi <- hi[is.finite(s) & is.finite(en) & s<86400 & en>0 & en>s]
hp <- read_private("hirid_pharma")
setnames(hp,"patientid","id")
hp[, tm:=round(timestamp(givenat),4)]
hp <- hp[,.(begin=any(bitwAnd(recordstatus,4L)>0L),stop=any(bitwAnd(recordstatus,256L)>0L)),
         by=.(id,pharmaid,infusionid,tm)]
hi[, start_key:=round(timestamp(interval_start),4)]
hi[, end_key:=round(timestamp(interval_end),4)]
hi <- hp[hi,on=.(id,pharmaid,infusionid,tm=start_key)]
setnames(hi,c("begin","stop"),c("begin_at_left","stop_at_left"))
hi <- hp[hi,on=.(id,pharmaid,infusionid,tm=end_key)]
setnames(hi,c("begin","stop"),c("begin_at_right","stop_at_right"))
hi[, channel:=paste(pharmaid,infusionid)]
hv <- read_private("hirid_vitals")
setnames(hv,"patientid","id")
hv[, item:=fcase(item==120L,"art",item==620L,"nip",default="hr")]
hv <- hv[is.finite(val) & sec>=0 & sec<86400]
h_end <- hv[, .(score_sec=pmin(86400,max(sec)+.0001)),by=id]
H <- h_end[H,on="id"]
H[, score_sec:=fcoalesce(score_sec,0)]
hi[, `:=`(confirmed=rate_status=="valid_positive" & en<=86400 & minutes<=60 &
              !is.na(begin_at_left) & !is.na(begin_at_right) &
              !(stop_at_left %in% TRUE) & !(begin_at_right %in% TRUE),
          rate=fifelse(drug=="VASO",2.5*rate_per_min,rate_per_min/weight_kg))]
pump <- hi[rate_status!="zero_dose", .(last_pos=max(en)), by=.(id,channel)]
stop_hints <- hi[en<86400 & ((stop_at_right %in% TRUE) | rate_status=="zero_dose"),
                 .(stop_candidate=max(en)),by=.(id,channel)]
pump <- stop_hints[pump,on=.(id,channel)]
hs <- pump[, .(stop_sec=if(all(is.finite(stop_candidate) & stop_candidate>=last_pos-1e-5 &
                               stop_candidate<86400)) round(max(stop_candidate),5) else NA_real_),by=id]
hs <- hi[rate_status!="zero_dose", .(last_evidence_hour=as.integer((max(pmin(en,86400))-.0001)%/%3600)),by=id][hs,on="id"]
hi <- hi[rate_status!="zero_dose", .(id,channel,s,en,rate,admin=confirmed,
                 type=fifelse(confirmed & is.finite(rate) & rate>0,"pos","unknown"))]
original_h <- fread(file.path(refresh,"inputs/hirid_validation_cohort_summary_1902.csv"),select="patientid")$patientid
empty_cmo <- data.table(id=integer(),cmo=numeric())
h_result <- run_screen("HiRID", H, hi, hv, hs, empty_cmo, original_h, 4746L, FALSE, is_hi=TRUE)

flow <- rbindlist(summary_rows)
stopifnot(identical(flow$previously_included,c(4871L,976L,976L,1902L)),
          all(flow$shock_n==flow$no_index+flow$fail_12h+flow$fail_windows_after_12h+flow$included),
          all(flow$included==flow$retained_v8+flow$newly_included),
          all(flow$valid_windows==flow$on_only+flow$off_only+flow$mixed))
write_public(flow,"新版入选流程与拟合覆盖")
capture.output(sessionInfo(),file=file.path(out,"RStudio_sessionInfo.txt"))
print(flow[, .(run,shock_n,no_index,fail_12h,fail_windows_after_12h,included,valid_windows)])
cat("NEW ELIGIBILITY COMPLETE IN RSTUDIO\n")
