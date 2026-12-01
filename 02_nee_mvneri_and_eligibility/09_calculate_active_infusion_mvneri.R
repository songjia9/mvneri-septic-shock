suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
out <- "修改_1/R1-M2_mVNERi三库重算"
prev <- "修改_1/R1-M2_输注时长配对审核"
b <- "数据和代码/model4871_refresh_20261018"
e <- "数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6"
hbase <- "数据和代码/hirid_q2_v1_3_exclude_1000462"
f <- function(p) fread(file.path(prev,"private",p))
write <- function(t,p) fwrite(t,file.path(out,paste0(p,".csv")),bom=TRUE,na="")
sweep <- function(iv, grid, vit) {
  stopifnot(all(iv$s<iv$en),all(iv$type %chin% c("pos","unknown")))
  hh <- grid[,.(id,hour,s=hour*3600,en=hour*3600+obs_sec)][en>s]
  setkey(hh,id,s,en)
  i <- foverlaps(iv,hh,by.x=c("id","s","en"),type="any",nomatch=0L)
  i[, `:=`(beg=pmax(s,i.s),end=pmin(en,i.en))]
  i <- i[end>beg]
  pos <- i[type=="pos"]
  setorder(pos,id,hour,beg,end)
  pos[, `:=`(previous=shift(cummax(end),fill=-Inf)),by=.(id,hour)]
  z <- pos[,.(active_sec=sum(pmax(0,end-pmax(beg,previous))),dose_sec=sum((end-beg)*rate)),by=.(id,hour)]
  issue <- i[type=="unknown",.(incomplete=TRUE),by=.(id,hour)]
  # An overlap within one channel is an ambiguity, but distinct pumps can run together.
  setorder(pos,id,hour,channel,beg,end)
  dup <- pos[,.(overlap=any(shift(cummax(end),fill=-Inf)>beg+1e-5)),by=.(id,hour,channel)][overlap==TRUE]
  issue <- unique(rbind(issue,dup[,.(id,hour,incomplete=TRUE)]))
  v <- vit[is.finite(val) & sec>=0 & sec<86400,.(id,sec,item,val=as.numeric(val))]
  setkey(pos,id,beg,end)
  v[, endv:=sec]
  hit <- foverlaps(v,pos,by.x=c("id","sec","endv"),nomatch=0L,which=TRUE)
  hit <- hit[v$sec[xid]<pos$end[yid]]
  va <- v[unique(hit$xid),.(dap=if(any(item=="art")) median(val[item=="art"]) else median(val[item=="nip"]),
          hr=median(val[item=="hr"])),by=.(id,hour=as.integer(sec%/%3600))]
  z <- z[grid,on=.(id,hour)]
  z <- issue[z,on=.(id,hour)]
  z <- va[z,on=.(id,hour)]
  z[, has_reconstructed_positive:=is.finite(active_sec) & active_sec>0]
  z[, usable:=has_reconstructed_positive & !(incomplete %in% TRUE)]
  z[, nee_on:=fifelse(usable,dose_sec/active_sec,NA_real_)]
  z
}
m11 <- "数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1"
pc <- function(p) fread(file.path(out,"private",p))
ts <- function(z) as.numeric(as.POSIXct(z,tz="UTC",format="%Y-%m-%d %H:%M:%OS"))
safe <- function(v) if(any(is.finite(v))) median(v[is.finite(v)]) else NA_real_
cutoff <- function(z,j) {
  z[order(sec),{
    before <- .SD[sec<0]
    after <- .SD[sec>=0 & v=="comfort measures only"]
    act <- if(nrow(before)) { one <- before[sec==max(sec)]; if(all(one$v=="comfort measures only")) one$sec[1] else NA_real_ } else NA_real_
    .(cmo=if(is.finite(act)) act else if(nrow(after)) as.numeric(min(after$sec)) else NA_real_,
      status_rows=.N)
  },by=id]
}
# Source records with uncertain eligibility are retained as support flags, not zeros.
merge_stop <- function(z,c,s,death_known,is_hi=FALSE) {
  z <- c[z,on="id"]
  z <- s[z,on="id"]
  z[, terminal_direct:=is.finite(stop_sec)&is.finite(cmo)&stop_sec>=cmo]
  z[, terminal_proxy:=is.finite(stop_sec)&is.finite(death)&death<=86400&
     death>=stop_sec&death-stop_sec<=21600]
  z[, hour_end:=hour*3600+obs_sec]
  # Time t=24h is included only as a boundary/terminal outcome, not as exposure.
  z[, candidate_zero:=obs_sec>0 & is.finite(stop_sec) & stop_sec<=hour*3600 &
        (hour>fcoalesce(as.numeric(last_evidence_hour),-1) | (stop_sec==hour*3600 & hour==last_evidence_hour)) &
        !(incomplete %in% TRUE) & !(has_reconstructed_positive %in% TRUE)]
  z[, zero_limit:=fifelse(is.finite(cmo),pmin(hour_end,cmo),hour_end)]
  z[, excluded_cmo:=candidate_zero & (terminal_direct | zero_limit<=hour*3600)]
  z[, excluded_death6h:=candidate_zero & !excluded_cmo & terminal_proxy]
  z[, terminal_screen:=if(is_hi) "CMO and precise death time unavailable" else
    fifelse(is.finite(cmo),"CMO recorded",fifelse(status_rows>0 & !is.na(status_rows),"Care status recorded without CMO","No verified CMO record"))]
  z[, death_screen_available:=death_known]
  z
}
make <- function(z,vt,name,v8cohort) {
  vv <- z[candidate_zero==TRUE & excluded_cmo==FALSE,.(id,hour,zero_limit)]
  vt <- vt[is.finite(val) & sec>=0 & sec<86400,.(id,sec,item,val=as.numeric(val),hour=as.integer(sec%/%3600))]
  off <- vt[vv,on=.(id,hour),nomatch=0,allow.cartesian=TRUE][sec<zero_limit,
   .(dap_off=if(any(item=="art")) median(val[item=="art"]) else median(val[item=="nip"]),
     hr_off=median(val[item=="hr"])),by=.(id,hour)]
  z <- off[z,on=.(id,hour)]
  z[, tested_on:=is.finite(nee_on)&nee_on>0&(is.finite(dap) & between(dap,20,120))&(is.finite(hr) & between(hr,30,200))]
  z[, tested_off_direct_only:=candidate_zero & !excluded_cmo & (is.finite(dap_off) & between(dap_off,20,120))&(is.finite(hr_off) & between(hr_off,30,200))]
  z[, tested_off:=tested_off_direct_only & !excluded_death6h]
  z[, state:=fcase(
    obs_sec<=0,"Outside observation",
    tested_on,"Valid on drug",
    tested_off,"Valid confirmed off drug",
    excluded_cmo,"Comfort care exclusion",
    excluded_death6h,"Death within 6h of stop",
    candidate_zero,"Confirmed off; insufficient vitals",
    has_reconstructed_positive %in% TRUE & incomplete %in% TRUE,"Ambiguous dose or overlap",
    incomplete %in% TRUE,"Dose or time unknown",
    has_reconstructed_positive %in% TRUE,"On drug; insufficient vitals",
    is.finite(last_evidence_hour)&hour<last_evidence_hour,"Pre-final-dose gap or unknown",
    default="Unconfirmed off or unknown")]
  z[, `:=`(nee_eff=fcase(tested_on,nee_on,tested_off,0,default=NA_real_),
       dap_use=fcase(tested_on,dap,tested_off,dap_off,default=NA_real_),
       hr_use=fcase(tested_on,hr,tested_off,hr_off,default=NA_real_))]
  z[, `:=`(mVNERi=dap_use/((nee_eff+.01)*hr_use),
    mVNERi_c02=dap_use/((nee_eff+.02)*hr_use),
    mVNERi_direct_only=fcase(tested_on,dap/((nee_on+.01)*hr),tested_off_direct_only,dap_off/(.01*hr_off),default=NA_real_),
    mVNERi_on_without_offset=fifelse(tested_on,dap/(nee_on*hr),NA_real_),
    mVNERi_on_c01=fifelse(tested_on,dap/((nee_on+.01)*hr),NA_real_))]
  z[, t:=hour%/%2L+1L]
  stopifnot(!anyDuplicated(z,by=c("id","hour")),z[,all(.N==24L),by=id][,all(V1)],
    z[,all(!tested_off | (!tested_on & candidate_zero & !excluded_death6h & !excluded_cmo))],
    all(z$mVNERi<=400+1e-10,na.rm=TRUE),all(z$mVNERi>0,na.rm=TRUE),
    all(is.finite(z$mVNERi)==(z$tested_on|z$tested_off)),
    z[tested_off==TRUE,all(abs(mVNERi-100*dap_use/hr_use)<1e-8)])
  w <- z[,.(mVNERi=safe(mVNERi),mVNERi_c02=safe(mVNERi_c02),
      mVNERi_direct_only=safe(mVNERi_direct_only),
      mVNERi_on_without_offset=safe(mVNERi_on_without_offset),mVNERi_on_c01=safe(mVNERi_on_c01),
      n_on=sum(tested_on),n_off=sum(tested_off),n_excluded_cmo=sum(excluded_cmo),n_excluded_death6h=sum(excluded_death6h),
      n_v8=sum(is.finite(old_y))),by=.(id,trajectory,source,t)]
  w[, `:=`(y=log10(mVNERi+.1),valid=is.finite(mVNERi))]
  r <- w[,.(v8_rebuilt_windows=sum(n_v8>0),n_on_windows=sum(n_on>0),
     n_off_windows=sum(n_off>0),new_windows=sum(valid),
     pure_off_windows=sum(n_on==0 & n_off>0),mixed_windows=sum(n_on>0 & n_off>0),
     potential_model=sum(valid)>0),by=.(id,trajectory,source)]
  stopifnot(setequal(r$id,v8cohort$id),all(v8cohort$v8_windows>=6),all(v8cohort$v8_drug_rule),
     nrow(w)==nrow(r)*12L,r[v8cohort,on="id",all(v8_rebuilt_windows==v8_windows)])
  r <- v8cohort[r,on="id"]
  per_path <- file.path(out,"private")
  fwrite(z[,.(id,trajectory,source,hour,state,obs_sec,nee_on,nee_eff,dap_use,hr_use,mVNERi,mVNERi_c02,mVNERi_direct_only,
    candidate_zero,stop_sec,cmo,death,terminal_proxy,terminal_direct,death_screen_available,terminal_screen,
    excluded_cmo,excluded_death6h)],file.path(per_path,paste0(name,"_hourly.csv")),na="")
  fwrite(w,file.path(per_path,paste0(name,"_windows.csv")),na="")
  fwrite(w[valid==TRUE,.(id,t,value=mVNERi,y,source,n_on,n_off)],file.path(per_path,paste0(name,"_LCMM_input.csv")),na="")
  fwrite(r,file.path(per_path,paste0(name,"_eligibility.csv")),na="")
  allr <- rbind(r,copy(r)[,trajectory:="All"])
  pp <- allr[,.(v8_eligible=.N,new_at_least_one=sum(potential_model),new_at_least_six=sum(new_windows>=6),new_at_least_six_on=sum(n_on_windows>=6),
      n_new_windows=sum(new_windows),n_on_windows=sum(n_on_windows),n_pure_off=sum(pure_off_windows),n_mixed=sum(mixed_windows),
      n_at_least_one_off=sum(n_off_windows>0)),by=trajectory][,database:=name]
  ww <- rbind(w,copy(w)[,trajectory:="All"])[,.(class_n=.N,v8_valid=sum(n_v8>0),scored=sum(valid),
   only_on=sum(n_on>0 & n_off==0),only_off=sum(n_off>0 & n_on==0),mixed=sum(n_on>0 & n_off>0),
   excluded_cmo=sum(n_excluded_cmo>0),excluded_death6h=sum(n_excluded_death6h>0),
   median_mVNERi=safe(mVNERi),p75_mVNERi=if(any(valid)) quantile(mVNERi[valid],.75) else NA_real_,
   median_pure_on=safe(mVNERi[n_on>0 & n_off==0]),median_pure_off=safe(mVNERi[n_off>0 & n_on==0])),by=.(trajectory,t)][,database:=name]
  ss <- z[,.(patients=uniqueN(id),hours=.N),by=.(trajectory,source,state)][,database:=name]
  term <- z[,.(has_cmo=any(is.finite(cmo)),has_proxy_time=any(death_screen_available),
    n_direct=sum(excluded_cmo),n_proxy=sum(excluded_death6h),n_off=sum(tested_off)),by=.(id,trajectory)][,
   .(n=.N,n_cmo_recorded=sum(has_cmo),n_proxy_time_screenable=sum(has_proxy_time),
     n_direct_cmo_excluded=sum(n_direct>0),hours_cmo_excluded=sum(n_direct),
     n_proxy_excluded=sum(n_proxy>0),hours_proxy_excluded=sum(n_proxy),
     n_off_usable=sum(n_off>0)),by=trajectory][,database:=name]
  list(patient=pp,window=ww,state=ss,terminal=term)
}
m <- f("mimic_hours.csv")
mt <- fread(file.path(m11,"icu_times.csv"),select=c("stay_id","tv","outtime","icu_death_time"))
setnames(m,"stay_id","id");setnames(mt,"stay_id","id")
m <- mt[,.(id,death=ts(icu_death_time)-ts(tv),
            exit=pmin(ts(outtime)-ts(tv),ts(icu_death_time)-ts(tv),na.rm=TRUE))][m,on="id"]
m[, obs_sec:=pmax(0,pmin(3600,pmin(exit,86400)-hour*3600))]
m[, `:=`(source="inputevents",old_y=old_y,dap=d_on,hr=hr_on,
   has_reconstructed_positive=old_nee>0 & !is.na(old_nee) & obs_sec>0,
   incomplete=(unknown_rate>0 | unknown_end>0 | excluded_status>0 | same_drug_overlap))]
m[, nee_on:=fifelse(!incomplete & active_sec>0,integrated/active_sec,NA_real_)]
# Raw positive intervals are truncated at Tv +24 h before cessation is inferred.
mi <- fread("数据和代码/septic_shock_mimiciv/stage12_sensitivity_v1/audit/pressor_intervals_beyond24.csv",
            select=c("stay_id","start_h","end_h","statusdescription"))
setnames(mi,"stay_id","id")
mi <- mi[m[,.(exit=first(exit)),by=id],on="id",nomatch=0L]
mi <- mi[start_h*3600<pmin(exit,86400)&end_h>0]
mi[,end_sec:=pmin(end_h*3600,exit,86400)]
ms <- mi[, {
  ep <- max(end_sec)
  known <- any(tolower(statusdescription[end_sec>=ep-1e-5]) %chin% c("stopped","finishedrunning"))
  .(stop_sec=if(known && ep<min(first(exit),86400)-1e-5) round(ep,5) else NA_real_)
},by=id]
me <- m[(has_reconstructed_positive|incomplete)&obs_sec>0,.(last_evidence_hour=max(hour)),by=id]
ms <- me[ms,on="id"]
mv <- pc("mimic_vitals.csv");setnames(mv,c("stay_id","itemid","valuenum"),c("id","item","val"))
mv[,item:=fcase(item==220045L,"hr",item==220180L,"nip",default="art")]
mc <- pc("mimic_code.csv");setnames(mc,"stay_id","id")
mcl <- fread(file.path(m11,"corrected/all_cohort.csv"),select=c("stay_id","analysis_set","is_primary","sustained_12h","w_valid_n","trajectory_eligible"))
m_source <- mcl[analysis_set=="main"&is_primary==1L]
mcl <- m_source[sustained_12h==1L&w_valid_n>=6L]
stopifnot(setequal(mcl$stay_id,m$id),all(mcl$trajectory_eligible==1L),nrow(mcl)==4871L)
M <- make(merge_stop(m,cutoff(mc),ms,TRUE),mv,"MIMIC-IV",
      mcl[,.(id=stay_id,v8_windows=w_valid_n,v8_drug_rule=sustained_12h==1)])
cat("MIMIC done.\n")
grid <- function(l) l[, .(hour=0:23),by=.(id,trajectory,source)]
# eICU: both bounding records required, predefined 60/120 min comparison.
el <- fread(file.path(b,"eicu/trajectory_eligible.csv"),select=c("patientunitstayid","tv_offset","unitdischargeoffset","shock_inclusion_basis"))
ep <- fread(file.path(b,"eicu/frozen_posterior_ng6.csv"),select=c("stay_id","class_label"))
setnames(el,"patientunitstayid","id")
setnames(ep,c("stay_id","class_label"),c("id","trajectory"))
el <- ep[el,on="id"]
el[, source:=fifelse(shock_inclusion_basis=="added_io_positive_305","IO","infusionDrug")]
eg <- grid(el)
eg <- el[,.(id,duration=(unitdischargeoffset-tv_offset)*60)][eg,on="id"]
eg[, obs_sec:=pmax(0,pmin(3600,duration-hour*3600))]
eo <- fread(file.path(e,"hourly_mvneri.csv"),select=c("patientunitstayid","hr","mvneri"))
setnames(eo,c("patientunitstayid","hr","mvneri"),c("id","hour","old_y"))
eg <- eo[eg,on=.(id,hour)]
stopifnot(nrow(eg)==976L*24L, !anyDuplicated(eg,by=c("id","hour")))
eold <- eg[,.(n=sum(is.finite(old_y))>0L),by=.(id,trajectory,t=hour%/%2L+1L)][,.(n=sum(n)),by=.(trajectory,t)]
e_ref <- fread(file.path(b,"eicu/frozen_observed_vs_predicted.csv"))
stopifnot(nrow(e_ref)==72L,nrow(eold)==72L,all(eold[e_ref,on=.(trajectory=class,t),n==i.n]))
ed <- f("eicu_doses.csv")
setnames(ed,"patientunitstayid","id")
ed <- el[,.(id,duration=(unitdischargeoffset-tv_offset)*60,source)][ed,on="id"]
ed <- ed[source=="infusionDrug" & mn<1440]
ed[, state:=fcase(conflict,"unknown",dose_status=="stop","stop",
                  is.finite(rate_std)&rate_std>0,"pos",default="unknown")]
ed <- ed[, .(state=if(uniqueN(state)==1L&&all(state!="pos")) first(state) else
                if(all(state=="pos")&&uniqueN(rate_std)==1L) "pos" else "unknown",
             r=if(all(state=="pos")&&uniqueN(rate_std)==1L) first(rate_std) else NA_real_,
             duration=first(duration)),by=.(id,channel=drug_class,mn)]
setorder(ed,id,channel,mn)
ed[, after:=shift(mn,type="lead"),by=.(id,channel)]
# A terminal positive or unclear administration record has no verified end.
ev0 <- f("eicu_vitals.csv"); ev1 <- f("eicu_nip.csv")
ev <- rbind(melt(ev0,id.vars=c("patientunitstayid","mn"),variable.name="item",value.name="val"),ev1[,.(patientunitstayid,mn,item="nip",val=nip)])
setnames(ev,"patientunitstayid","id"); ev[, `:=`(sec=mn*60,val=as.numeric(val))]
# Exact ICU death time, when known, is the ICU exit offset for expired ICU discharges.
eevt <- fread(file.path(b,"eicu/trajectory_eligible.csv"),
 select=c("patientunitstayid","w_valid_n","sustained_12h","trajectory_eligible","icu_death",
          "tv_offset","unitdischargeoffset","unitdischargestatus"))
setnames(eevt,"patientunitstayid","id")
stopifnot(nrow(eevt)==976L,all(eevt$trajectory_eligible==1L),all(eevt$sustained_12h==1L),
    all(eevt$icu_death==as.integer(tolower(eevt$unitdischargestatus)=="expired")))
e_source <- fread(file.path(e,"mvneri_windows_all.csv"),select=c("patientunitstayid","sustained_12h","w_valid_n"))
stopifnot(nrow(e_source)==2235L, setequal(e_source[sustained_12h==1L&w_valid_n>=6L,patientunitstayid],eevt$id))
code <- pc("eicu_code.csv");setnames(code,"patientunitstayid","id")
ei <- ed[state!="stop",.(id,channel,s=pmax(0,mn*60),
    en=pmin(duration,86400,fcoalesce(after*60,duration)),
    rate=r*fcase(channel=="PHE",.1,channel=="DOP",.01,channel=="VASO",2.5,default=1),
    type=fifelse(state=="pos" & is.finite(after) & after-mn<=120,"pos","unknown"))][en>s]
# Evidence of all previously observed pumps stopping; no dose-rate carry past the 24 h boundary.
eschan <- ed[order(mn), if(any(state!="stop")) .(last_state=tail(state,1),end_min=tail(mn,1)) else NULL,by=.(id,channel)]
es <- eschan[,.(stop_sec=if(all(last_state=="stop")) max(end_min)*60 else NA_real_),by=id]
es <- ed[mn>=0&state!="stop",.(last_evidence_hour=max(mn%/%60)),by=id][es,on="id"]
E0 <- sweep(ei,eg,ev)
io <- fread(file.path(e,"io_pressor_hourly.csv"))
setnames(io,c("patientunitstayid","hr"),c("id","hour"))
io <- io[eg[source=="IO",.(id,hour)],on=.(id,hour)]
stopifnot(all(is.finite(io$io_covered_min)),!anyDuplicated(io,by=c("id","hour")))
io[, nee_ir:=ne+epi+dop/100+phe/10+2.5*vaso]
iow <- E0[source=="IO",.(id,hour,obs_sec)]
io <- iow[io,on=.(id,hour)]
# Use the audited V8 I/O dose reconstruction only for fully covered hours
# wholly before exit. It is interval-averaged estimated exposure, not pump time.
io[, keep:=nee_computable==1 & io_covered_min==60 & io_unknown_min==0 & obs_sec==3600 & nee_ir>0]
vf <- ev[is.finite(val) & sec>=0,.(dap=if(any(item=="art")) median(val[item=="art"]) else median(val[item=="nip"]),
                                     hr=median(val[item=="hr"])),by=.(id,hour=as.integer(sec%/%3600))]
io <- vf[io,on=.(id,hour)]
E0[io,on=.(id,hour),`:=`(nee_on=fifelse(i.keep,i.nee_ir,NA_real_),dap=i.dap,hr=i.hr,
  has_reconstructed_positive=i.io_covered_min>0,
  incomplete=!i.keep,active_sec=fifelse(i.keep,3600,NA_real_))]
E0 <- eevt[,.(id,death=fifelse(icu_death==1,(unitdischargeoffset-tv_offset)*60,NA_real_))][E0,on="id"]
E <- make(merge_stop(E0,cutoff(code),es,TRUE),ev,"eICU",
          eevt[,.(id,v8_windows=w_valid_n,v8_drug_rule=sustained_12h==1L)])
cat("eICU done.\n")
# HiRID: use versioned Q2 intervals, join raw start/stop flags, cap uncertain gaps.
hl <- fread(file.path(b,"inputs/hirid_validation_cohort_summary_1902.csv"),select=c("patientid","tv_datetime"))
hp <- fread(file.path(b,"hirid/hirid_ng6_frozen_assignment_1902.csv"),select=c("patientid","class","valid_windows"))
hw <- fread("数据和代码/hirid_q3_v1_3_parts_abc/hirid_q3_weight.csv",select=c("patientid","weight_kg"))
hc <- merge(merge(hl,hp,by="patientid"),hw,by="patientid",all.x=TRUE)
setnames(hc,c("patientid","class"),c("id","trajectory"))
hc[, source:="pharma"]
stopifnot(nrow(hc)==1902L,all(hc$weight_kg>0))
hg <- grid(hc); hg[, obs_sec:=3600]
ho <- fread(path.expand("~/Downloads/hirid_validation_hourly_1902.csv"),select=c("patientid","hour","mvneri"))
setnames(ho,c("patientid","mvneri"),c("id","old_y"))
hg <- ho[hg,on=.(id,hour)]
stopifnot(nrow(hg)==1902L*24L,!anyDuplicated(hg,by=c("id","hour")),hg[is.finite(old_y),uniqueN(id)]==1902L)
hold <- hg[,.(n=sum(is.finite(old_y))>0L),by=.(id,trajectory,t=hour%/%2L+1L)][,.(n=sum(n)),by=.(trajectory,t)]
h_ref <- fread(file.path(b,"hirid/hirid_ng6_observed_vs_frozen_curve.csv"))
stopifnot(nrow(h_ref)==72L,nrow(hold)==72L,all(hold[h_ref,on=.(trajectory=class,t=window),n==n_observed]))
iv <- fread(file.path(hbase,"hirid_q2_pressor_rates.csv"),select=c("patientid","pharmaid","infusionid","drug","interval_start","interval_end","minutes","rate_per_min","rate_status"))
setnames(iv,"patientid","id")
iv <- hc[iv,on="id",nomatch=0L]
ts <- function(z) as.numeric(as.POSIXct(z,tz="UTC",format="%Y-%m-%d %H:%M:%OS"))
iv[, `:=`(s=ts(interval_start)-ts(tv_datetime),en=ts(interval_end)-ts(tv_datetime))]
iv <- iv[s<86400 & en>0 & en>s]
hf <- f("hirid_pharma.csv")
setnames(hf,"patientid","id")
hf[, tm:=round(ts(givenat),4)]
hf <- hf[,.(begin=any(bitwAnd(recordstatus,4L)>0L),stop=any(bitwAnd(recordstatus,256L)>0L)),by=.(id,pharmaid,infusionid,tm)]
iv[, kt:=round(ts(interval_start),4)]
iv <- hf[iv,on=.(id,pharmaid,infusionid,tm=kt)]
setnames(iv,c("begin","stop"),c("begin_at_left","stop_at_left"))
iv[, kd:=round(ts(interval_end),4)]
iv <- hf[iv,on=.(id,pharmaid,infusionid,tm=kd)]
setnames(iv,c("begin","stop"),c("begin_at_right","stop_at_right"))
hv <- f("hirid_vitals.csv")
setnames(hv,"patientid","id")
hv[,item:=fcase(item==120L,"art",item==620L,"nip",default="hr")]
# Do not infer departure or death from disposition or prolonged absence of vitals.
# The last directly observed usable vital timestamp is only a data-support limit.
hv <- hv[is.finite(val)&sec>=0]
h_end <- hv[,.(obs_end=min(86400,max(sec)+.0001)),by=id]
hg <- h_end[hg,on="id"]
hg[, obs_sec:=pmax(0,pmin(3600,fcoalesce(obs_end,0)-hour*3600))]
hi <- iv[rate_status!="zero_dose",.(id,channel=paste(pharmaid,infusionid),
     s=pmax(0,s),en=pmin(86400,en),
     rate=ifelse(drug=="VASO",2.5*rate_per_min,rate_per_min/weight_kg),
     type=fifelse(rate_status=="valid_positive" & en<=86400 & minutes<=60 & !(stop_at_left %in% TRUE) &
               !(begin_at_right %in% TRUE) & !is.na(begin_at_left) & !is.na(begin_at_right),"pos","unknown"))]
# An explicit stop or a documented zero after the final positive interval on
# every observed pump is required. Blank intervals cannot certify cessation.
hpump <- iv[rate_status!="zero_dose",.(last_pos=max(en)),
     by=.(id,channel=paste(pharmaid,infusionid))]
hs0 <- iv[en<86400 & ((stop_at_right %in% TRUE) | rate_status=="zero_dose"),
      .(stop_candidate=max(en)),by=.(id,channel=paste(pharmaid,infusionid))]
hpump <- hs0[hpump,on=.(id,channel)]
hs <- hpump[,.(stop_sec=if(all(is.finite(stop_candidate)&stop_candidate>=last_pos-1e-5 &
                             stop_candidate<86400)) round(max(stop_candidate),5) else NA_real_),by=id]
he <- iv[rate_status!="zero_dose",.(last_evidence_hour=as.integer(max(pmin(en,86400)-.0001)%/%3600)),by=id]
hs <- he[hs,on="id"]
H0 <- sweep(hi,hg,hv)
H0[,death:=NA_real_]
hcmo <- data.table(id=integer(),cmo=numeric(),status_rows=integer())
# Reproduce historic HiRID eligibility with the original positive-hour proxy.
hhist <- fread("数据和代码/hirid_q3_v1_3_parts_abc/hirid_q3_nee_hourly.csv",select=c("patientid","hour","nee"))
hsrc <- fread("数据和代码/hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv",select="patientid")
hw6 <- fread("数据和代码/hirid_q4_v1_3_results/hirid_q4_trajectory_windows.csv",select=c("patientid","window"))
nh <- hhist[is.finite(nee)&nee>1e-12,.(v8_pos_hours=uniqueN(hour)),by=patientid]
nw <- hw6[,.(v8_windows=uniqueN(window)),by=patientid]
hh0 <- nh[nw[hsrc,on="patientid"],on="patientid"]
hh0 <- hh0[v8_windows>=6L & v8_pos_hours>=12L]
stopifnot(nrow(hsrc)==4746L,uniqueN(hw6$patientid)==2080L,nrow(hh0)==1904L,nrow(hc)==1902L,
    all(hc$id %in% hh0$patientid), length(setdiff(hh0$patientid,hc$id))==2L)
hwv <- hh0[hc,on=.(patientid=id),.(id=patientid,v8_windows,v8_drug_rule=v8_pos_hours>=12L)]
H <- make(merge_stop(H0,hcmo,hs,FALSE,is_hi=TRUE),hv,"HiRID",hwv)
cat("HiRID done.\n")
for (n in names(M)) write(rbindlist(list(M[[n]],E[[n]],H[[n]])),paste0(n,"_audit"))
flow <- data.table(database=c("MIMIC-IV","eICU","HiRID"),
  source_shock=c(nrow(m_source),nrow(e_source)+2L,nrow(hsrc)),
  fail_duration=c(m_source[sustained_12h==0L,.N],e_source[sustained_12h==0L,.N],
                  uniqueN(hw6$patientid)-nrow(hh0)),
  fail_windows=c(m_source[sustained_12h==1L&w_valid_n<6L,.N],
                 e_source[sustained_12h==1L&w_valid_n<6L,.N],nrow(hsrc)-uniqueN(hw6$patientid)),
  other_excluded=c(0L,2L,2L),eligible_v8=c(nrow(mcl),nrow(eevt),nrow(hwv)),
  order=c("duration then windows","duration then windows","windows then duration"))
stopifnot(all(flow$source_shock-flow$fail_duration-flow$fail_windows-flow$other_excluded==flow$eligible_v8),
  identical(flow$eligible_v8,c(4871L,976L,1902L)))
write(flow,"V8_eligibility_reconciliation")
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
cat("THREE DATABASES COMPLETE. RSTUDIO=", Sys.getenv("RSTUDIO"),"\n")
