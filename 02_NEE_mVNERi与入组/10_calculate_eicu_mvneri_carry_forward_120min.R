suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
out <- "修改_1/R1-M2_eICU_120分钟前值延续"
strict <- "修改_1/R1-M2_mVNERi三库重算"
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
pc <- function(p) fread(file.path(strict,"private",p))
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
# At most 120 minutes after each verified positive dose. Unknown records
# interrupt carry; the unresolved remainder of a long gap is never zero.
ei <- ed[state!="stop", .(id,channel,mn,state,r,
   s=pmax(0,mn*60),en=pmin(duration,86400,fcoalesce(after*60,duration)),
   positive_end=pmin(duration,86400,fcoalesce(after*60,duration),(mn+120)*60))]
ei[, rate:=r*fcase(channel=="PHE",.1,channel=="DOP",.01,channel=="VASO",2.5,default=1)]
ei <- rbind(ei[state=="pos",.(id,channel,s,en=positive_end,rate,type="pos")],
   ei[state=="pos",.(id,channel,s=pmax(s,positive_end),en,rate=NA_real_,type="unknown")],
   ei[state=="unknown",.(id,channel,s,en,rate=NA_real_,type="unknown")])[en>s]
stopifnot(ei[type=="pos",all(en-s<=7200)],ei[type=="pos",all(is.finite(rate)&rate>0)])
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

load_paired <- function(suffix,by) {
  a <- fread(file.path(strict,"private",paste0("eICU_",suffix,".csv")))
  z <- fread(file.path(out,"private",paste0("eICU_",suffix,".csv")))
  stopifnot(!anyDuplicated(a,by=by),!anyDuplicated(z,by=by),nrow(a)==nrow(z),
           fsetequal(a[,..by],z[,..by]))
  keys <- intersect(c(by,"trajectory","source"),names(a))
  for (v in setdiff(names(a),keys)) setnames(a,v,paste0("strict_",v))
  merge(a,z,by=keys)
}
p <- load_paired("eligibility","id")
w <- load_paired("windows",c("id","t"))
h <- load_paired("hourly",c("id","hour"))
stopifnot(nrow(p)==976L,nrow(w)==976L*12L,nrow(h)==976L*24L,
  all(p$v8_windows==p$strict_v8_windows),all(p$v8_drug_rule&p$strict_v8_drug_rule),
  p[source=="IO",all(new_windows==strict_new_windows)],
  w[source=="IO",isTRUE(all.equal(mVNERi,strict_mVNERi,tolerance=0))],
  h[,all(candidate_zero==strict_candidate_zero & excluded_cmo==strict_excluded_cmo & excluded_death6h==strict_excluded_death6h)],
  !any(h$state=="Valid confirmed off drug"&h$strict_state!="Valid confirmed off drug"),
  !any(w$strict_valid & !w$valid))
p[, change:=fcase(strict_new_windows==0L&new_windows>0L,"Recovered",
  strict_new_windows>0L&new_windows>0L,"Kept",
  strict_new_windows>0L&new_windows==0L,"Lost",default="Neither")]
pp <- rbind(p,copy(p)[,trajectory:="All"],copy(p)[,source:="All"],
            copy(p)[,`:=`(trajectory="All",source="All")])
pa <- pp[,.(n=.N,strict_any=sum(strict_new_windows>0),locf_any=sum(new_windows>0),
   recovered=sum(change=="Recovered"),lost=sum(change=="Lost"),
   strict_ge6=sum(strict_new_windows>=6),locf_ge6=sum(new_windows>=6),
   strict_on_ge6=sum(strict_n_on_windows>=6),locf_on_ge6=sum(n_on_windows>=6),
   strict_total=sum(strict_new_windows),locf_total=sum(new_windows),
   strict_any_off=sum(strict_n_off_windows>0),locf_any_off=sum(n_off_windows>0)),
  by=.(trajectory,source)]
wa <- rbind(w,copy(w)[,trajectory:="All"],copy(w)[,source:="All"],
            copy(w)[,`:=`(trajectory="All",source="All")])
wa <- wa[,.(n=.N,v8=sum(n_v8>0),strict=sum(strict_valid),locf=sum(valid),
     shared=sum(strict_valid&valid),added=sum(!strict_valid&valid),dropped=sum(strict_valid&!valid),
     strict_on=sum(strict_n_on>0),locf_on=sum(n_on>0),strict_on_only=sum(strict_n_on>0&strict_n_off==0),
     locf_on_only=sum(n_on>0&n_off==0),strict_off_only=sum(strict_n_on==0&strict_n_off>0),
     locf_off_only=sum(n_on==0&n_off>0),strict_mixed=sum(strict_n_on>0&strict_n_off>0),locf_mixed=sum(n_on>0&n_off>0),
     strict_shared_median=safe(strict_mVNERi[strict_valid&valid]),
     locf_shared_median=safe(mVNERi[strict_valid&valid]),
     locf_new_median=safe(mVNERi[!strict_valid&valid]),
     median_absolute_delta=safe(abs(mVNERi[strict_valid&valid]-strict_mVNERi[strict_valid&valid]))),
   by=.(trajectory,source,t)]
ch <- h[,.(hours=.N,patients=uniqueN(id)),by=.(trajectory,source,strict_state,state)]
write(pa,"覆盖_人数比较")
write(wa,"覆盖_逐窗比较")
write(ch,"状态转换_小时")
write(p[,.(id,source,trajectory,change,strict_new_windows,new_windows,strict_n_on_windows,n_on_windows)],
      "private/逐人配对核对")
stats <- w[strict_valid&valid,.(n=.N, unchanged=sum(abs(mVNERi-strict_mVNERi)<1e-9),
     median_abs_diff=median(abs(mVNERi-strict_mVNERi)),
     p95_abs_diff=unname(quantile(abs(mVNERi-strict_mVNERi),.95))),
   by=source]
write(stats,"共同有效窗_数值")
stopifnot(pa[trajectory=="All"&source=="All",strict_any]==667L,
          pa[trajectory=="All"&source=="All",strict_total]==5595L)
cat("eICU comparison completed. RSTUDIO=",Sys.getenv("RSTUDIO"),"\n")
print(pa[trajectory=="All"|trajectory=="C5"])
print(wa[trajectory=="C5"&source=="All"&t>=10])
