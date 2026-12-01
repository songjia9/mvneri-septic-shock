suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
out <- "修改_1/R1-M2_输注时长配对审核"
b <- "数据和代码/model4871_refresh_20261018"
e <- "数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6"
hbase <- "数据和代码/hirid_q2_v1_3_exclude_1000462"
f <- function(p) fread(file.path(out,"private",p))
write <- function(t,p) fwrite(t,file.path(out,paste0(p,".csv")),bom=TRUE,na="")
win <- function(x,k,cols) {
  x[, t:=hour%/%2L+1L]
  x[,lapply(.SD,function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_),
    by=c(k,"trajectory","t"),.SDcols=cols]
}
m <- f("mimic_hours.csv")
stopifnot(nrow(m)==4871L*24L,!anyDuplicated(m,by=c("stay_id","hour")))
badrep <- m[obs_h>0 & abs(old_nee-reproduced_nee)>pmax(1e-8,abs(old_nee)*1e-6)]
stopifnot(nrow(badrep)==0L)
stopifnot(m[obs_h>0,all((is.na(d_full)|d_full<20|d_full>120)==is.na(dap_valid) &
                        (is.na(hr_full)|hr_full<30|hr_full>200)==is.na(hr_valid))],
          m[!is.na(dap_valid),all(abs(dap_valid-d_full)<1e-9)],
          m[!is.na(hr_valid),all(abs(hr_valid-hr_full)<1e-9)])
m[, clean:=!(unknown_rate>0|unknown_end>0|excluded_status>0|same_drug_overlap)]
m[, partial:=is.finite(active_sec)&active_sec<obs_h*3600-.001]
m[, nee_active:=fifelse(clean & active_sec>0,integrated/active_sec,NA_real_)]
m[, method_a:=dap_valid/(hr_valid*nee_active)]
m[, method_b:=fifelse(between(d_on,20,120)&between(hr_on,30,200),d_on/(hr_on*nee_active),NA_real_)]
m[!is.finite(method_a),method_a:=NA_real_]
m[!is.finite(method_b),method_b:=NA_real_]
stopifnot(m[clean&is.finite(active_sec)&!partial,all(abs(nee_active-old_nee)<=pmax(1e-8,1e-6*old_nee))])
m[, end_before_hour_end_last_24:=end_before_hour_end_last_24 %in% TRUE]
hour_fn <- function(d) d[,.(n_hours=.N,positive_v8=sum(old_nee>0,na.rm=TRUE),
  clean_partial=sum(clean&partial),excluded_positive=sum(!clean&old_nee>0,na.rm=TRUE),
  unknown_end=sum(unknown_end>0),bolus_rewritten=sum(excluded_status>0),
  same_drug_overlap=sum(same_drug_overlap),
  revised_rate_ge_2x=sum(nee_active>=2*old_nee & old_nee>0,na.rm=TRUE),
  median_act_min_partial=median(active_sec[clean&partial]/60,na.rm=TRUE),
  n_v8_valid=sum(is.finite(old_y)),n_a_valid=sum(is.finite(method_a)),n_b_valid=sum(is.finite(method_b)),
  v8_gt200=sum(old_y>200,na.rm=TRUE),a_gt200=sum(method_a>200,na.rm=TRUE),
  b_gt200=sum(method_b>200,na.rm=TRUE),
  both_a_b_v8_gt200=sum(old_y>200 & is.finite(method_b),na.rm=TRUE),
  both_a_b_a_gt200=sum(method_a>200 & is.finite(method_b),na.rm=TRUE),
  both_a_b_b_gt200=sum(method_b>200 & is.finite(old_y),na.rm=TRUE),
  both_a_b_n=sum(is.finite(old_y)&is.finite(method_b)),
  old_spikes_resolved_by_dose=sum(old_y>200 & method_a<=200,na.rm=TRUE),
  dose_spikes_no_longer_observable_b=sum(method_a>200 & !is.finite(method_b),na.rm=TRUE)),by=trajectory]
mh <- rbindlist(lapply(list(All=m,Partial=m[clean&partial],Last24Partial=m[clean&partial&end_before_hour_end_last_24]),identity),idcol="subset")
write(mh[,hour_fn(.SD),by=subset],"MIMIC_hourly_paired")
mw <- win(m,"stay_id",c("old_y","method_a","method_b"))
summ <- function(d) d[, .(class_n=.N,v8_n=sum(is.finite(old_y)),a_n=sum(is.finite(method_a)),b_n=sum(is.finite(method_b)),
  a_shared_old=sum(is.finite(method_a)&is.finite(old_y)),b_shared_old=sum(is.finite(method_b)&is.finite(old_y)),
  v8_gt200=sum(old_y>200,na.rm=TRUE),a_gt200=sum(method_a>200,na.rm=TRUE),b_gt200=sum(method_b>200,na.rm=TRUE),
  v8_median=median(old_y,na.rm=TRUE),a_median=median(method_a,na.rm=TRUE),b_median=median(method_b,na.rm=TRUE),
  v8_b_shared_median=median(old_y[is.finite(method_b)&is.finite(old_y)],na.rm=TRUE),
  b_v8_shared_median=median(method_b[is.finite(method_b)&is.finite(old_y)],na.rm=TRUE)),by=.(trajectory,t)]
stopifnot(mw[,sum(is.finite(old_y))]==53133L)
write(summ(mw),"MIMIC_window_paired")
m_by_id <- mw[,lapply(.SD,function(v) sum(is.finite(v))),by=.(stay_id,trajectory),
              .SDcols=c("old_y","method_a","method_b")]
write(m_by_id[,.(class_n=.N,v8_six_or_more=sum(old_y>=6),a_six_or_more=sum(method_a>=6),
   b_six_or_more=sum(method_b>=6),v8_total_windows=sum(old_y),
   a_total_windows=sum(method_a),b_total_windows=sum(method_b)),by=trajectory],"MIMIC_cohort_support")
stopifnot(all(m[, .N,by=trajectory]$N > 0))
cat("MIMIC replication passed, all doses and vital signs.\n")
rm(mh)
# External interval reconstruction. Units: seconds relative to Tv throughout.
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
  z[, mv_on:=fifelse(usable & between(dap,20,120) & between(hr,30,200),dap/(hr*nee_on),NA_real_)]
  z
}
ex_summary <- function(z) {
  h <- z[, .(obs_h=sum(obs_sec>0),pos_h=sum(has_reconstructed_positive),reconstructable_h=sum(usable),
              unassessable_h=sum(incomplete %in% TRUE),
              partial_h=sum(usable & active_sec<obs_sec-1e-4,na.rm=TRUE),
              vital_pair_h=sum(is.finite(mv_on)),old_valid_h=sum(is.finite(old_y)),
              old_valid_and_reconstructable_h=sum(is.finite(old_y)&usable),
              old_valid_and_vital_pair_h=sum(is.finite(old_y)&is.finite(mv_on))),
         by=.(trajectory,source)]
  q <- z[,.(old=any(is.finite(old_y)),pos=any(usable),paired=any(is.finite(mv_on))),by=.(id,trajectory,source,t=hour%/%2L+1L)]
  s <- q[,.(class_n=.N,v8_any=sum(old),interval_any=sum(pos),new_vital_pair_any=sum(paired),
            old_and_new_pair=sum(old&paired)),by=.(trajectory,source,t)]
  p <- q[, .(old=sum(old),positive=sum(pos),n_pairs=sum(paired)),by=.(id,trajectory,source)][,
     .(class_n=.N,any_interval=sum(positive>=1),six_interval_windows=sum(positive>=6),
     any_vital_pair=sum(n_pairs>=1),six_vital_windows=sum(n_pairs>=6),v8_six_windows=sum(old>=6)),
     by=.(trajectory,source)]
  list(hours=h,windows=s,cohort=p)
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
ed <- ed[source=="infusionDrug"]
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
setnames(ev,"patientunitstayid","id"); ev[, sec:=mn*60]
ea <- list()
for (gap in c(60,120)) {
  ei <- ed[state!="stop", .(id,channel,
       s=pmax(0,mn*60),en=pmin(duration,86400,fcoalesce(after*60,duration)),
       rate=r*fcase(channel=="PHE",.1,channel=="DOP",.01,channel=="VASO",2.5,default=1),
       type=fifelse(state=="pos" & is.finite(after) & after-mn<=gap,"pos","unknown"))][en>s]
  a <- ex_summary(sweep(ei,eg,ev))
  ea[[as.character(gap)]] <- lapply(a,function(z) z[,gap_limit_min:=gap])
}
for (nm in names(ea[[1]])) write(rbindlist(lapply(ea,`[[`,nm)),paste0("eICU_",nm))
# Audit availability of explicit concentrations only in the separate I/O source.
io <- fread(file.path(e,"io_pressor_hourly.csv"))
setnames(io,c("patientunitstayid","hr"),c("id","hour"))
ii <- io[eg[source=="IO"],on=.(id,hour)]
ii[, t:=hour%/%2L+1L]
iw <- ii[,.(io_any_pos=any(io_covered_min>0,na.rm=TRUE),
      explicit_full=any(io_explicit_min==60 & io_unknown_min==0 & io_default_min==0,na.rm=TRUE)),by=.(id,trajectory,t)]
write(iw[,.(n=.N,any_positive_volume_interval=sum(io_any_pos),any_full_hour_explicit=sum(explicit_full)),by=.(trajectory,t)],"eICU_IO_evidence_only")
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
write(iv[,.(n_pos=sum(rate_status=="valid_positive"),
  pos_after_explicit_stop=sum(rate_status=="valid_positive"&stop_at_left %in% TRUE),
  pos_ending_at_explicit_begin=sum(rate_status=="valid_positive"&begin_at_right %in% TRUE),
  pos_missing_start_flag_data=sum(rate_status=="valid_positive"&is.na(begin_at_left)),
  pos_missing_end_flag_data=sum(rate_status=="valid_positive"&is.na(begin_at_right)),
  pos_ending_in_stop=sum(rate_status=="valid_positive"&stop_at_right %in% TRUE)),by=trajectory],"HiRID_interval_records")
hv <- f("hirid_vitals.csv")
setnames(hv,"patientid","id")
hv[,item:=fcase(item==120L,"art",item==620L,"nip",default="hr")]
ha <- list()
for (gap in c(30,60)) {
  hi <- iv[rate_status!="zero_dose",.(id,channel=paste(pharmaid,infusionid),
     s=pmax(0,s),en=pmin(86400,en),
     rate=ifelse(drug=="VASO",2.5*rate_per_min,rate_per_min/weight_kg),
     type=fifelse(rate_status=="valid_positive" & minutes<=gap & !(stop_at_left %in% TRUE) &
               !(begin_at_right %in% TRUE) & !is.na(begin_at_left) & !is.na(begin_at_right),"pos","unknown"))]
  a <- ex_summary(sweep(hi,hg,hv))
  ha[[as.character(gap)]] <- lapply(a,function(z) z[,gap_limit_min:=gap])
}
for (nm in names(ha[[1]])) write(rbindlist(lapply(ha,`[[`,nm)),paste0("HiRID_",nm))
cat("HiRID done.\n")
# Show the audit's observed values and coverage, no estimated trajectory.
library(ggplot2)
library(patchwork)
c5 <- melt(summ(mw)[trajectory=="C5"],id.vars=c("t","class_n"),
           measure.vars=list(c("v8_n","a_n","b_n"),c("v8_median","a_median","b_median")),
           value.name=c("n","median"))
c5[, Method:=factor(variable,levels=1:3,labels=c("V8","Active-time NEE","Active-time NEE and on-infusion vitals"))]
p <- ggplot(c5,aes(t,median,colour=Method))+geom_line()+geom_point()+
 scale_x_continuous(breaks=1:12)+labs(x=NULL,y="Observed median mVNERi",title="MIMIC-IV C5: observed mVNERi")+
 theme_bw(base_size=11)+theme(legend.position="bottom")
q <- ggplot(c5,aes(t,n,colour=Method))+geom_line()+geom_point()+
 scale_x_continuous(breaks=1:12)+labs(x="Two-hour window after Tv",y="Patients with valid mVNERi",title="Patients contributing observations (C5, n = 311)")+
 theme_bw(base_size=11)+theme(legend.position="bottom")
ggsave(file.path(out,"MIMIC_C5_配对审核.png"),(p/q)+patchwork::plot_layout(guides="collect") &
 theme(legend.position="bottom"),width=8.5,height=6,dpi=180,bg="white")

capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
cat("PAIR AUDIT PASS.\n")
