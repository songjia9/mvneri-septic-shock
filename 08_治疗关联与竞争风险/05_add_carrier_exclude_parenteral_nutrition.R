Sys.setenv(TZ="UTC")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
p <- as.data.table(readRDS("../R1-M1_液体协变量更新_v4/private/R1-M1_patient_level_4547_fluid_v4.rds"))
c <- p[!is.na(post24_iv_fluid_transfusion_ml),.(stay_id,tv,landmark_time,intime,icu_death,
                                                    post24_iv_fluid_transfusion_ml)]
stopifnot(nrow(c)==4323L,sum(c$icu_death)==1048L,all(c$intime<=c$tv))
readgz <- function(f,...) fread(cmd=paste("/usr/bin/gzip -dc",shQuote(f)),...)
e <- readgz("../R1-M1_液体与协变量提取/private/source/inputevents.csv.gz")
e[,source_row:=.I]
for (k in c("ordercategoryname","ordercategorydescription","ordercomponenttypedescription","statusdescription","amountuom","label"))
  set(e,j=k,value=fcoalesce(trimws(e[[k]]),""))
e <- e[trimws(ordercomponenttypedescription)=="Mixed solution" &
       substr(ordercategoryname,1L,2L) %chin% c("01","08","10") & stay_id %in% c$stay_id &
       !grepl("rewritten|cancel|not given|not started|error",statusdescription,ignore.case=TRUE)]
stopifnot(all(e$itemid %in% c(225158L,220949L,225943L,225944L,228140L,226089L)))
pk <- c("stay_id","itemid","orderid","linkorderid","starttime","endtime","amount","amountuom","rate","rateuom",
        "ordercategoryname","ordercomponenttypedescription","statusdescription")
e <- e[!duplicated(e,by=pk)]
e[c,on=.(stay_id),`:=`(lo=as.numeric(i.tv),hi=as.numeric(i.landmark_time))]
e[, `:=`(s=as.numeric(starttime),t=as.numeric(endtime),
          amount_ml=fcase(tolower(amountuom)=="ml",amount,tolower(amountuom)=="l",1000*amount,
                          default=NA_real_))]
e[,secs:=t-s]
e[,point:=(ordercategorydescription=="Bolus" & between(secs,0,60))]
e[,overlap:=pmax(0,pmin(t,hi)-pmax(s,lo))]
e <- e[(overlap>0 & !point) | (s>=lo & s<hi & (point | secs<=0))]
e[,valid:=is.finite(amount_ml) & amount_ml>=0 & (amount_ml==0|point|secs>0)]
e[,ml_window:=fifelse(valid,amount_ml*fifelse(point,1,overlap/pmax(secs,1)),NA_real_)]
stopifnot(all(e[valid==TRUE,ml_window>=0 & ml_window<=amount_ml+1e-7]))
ledger <- readgz("../R1-M1_首24h补液及输血_v2/private/post24_candidate_ledger_v2.csv.gz",
                 select=c("source_row","status"))
stopifnot(!any(e$source_row %in% ledger[status=="included",source_row]))
s <- e[,.(carrier_ml=sum(ml_window,na.rm=TRUE),carrier_records=.N,
          unresolved_carrier_records=sum(!valid)),by=stay_id]
c[s,on=.(stay_id),`:=`(carrier_ml=i.carrier_ml,carrier_records=i.carrier_records,
                         unresolved_carrier_records=i.unresolved_carrier_records)]
for (k in c("carrier_ml","carrier_records","unresolved_carrier_records")) {
  v <- c[[k]];v[is.na(v)] <- 0;set(c,j=k,value=v)
}
c[,including_carrier_ml:=fifelse(unresolved_carrier_records==0L,
                                post24_iv_fluid_transfusion_ml+carrier_ml,NA_real_)]
stopifnot(c[is.na(including_carrier_ml),.N]==1L,c[is.na(including_carrier_ml),sum(icu_death)]==0L)
fwrite(e[,.(stay_id,source_row,itemid,label,ordercategoryname,starttime,endtime,amount,amountuom,
             valid,ml_window)],"private/carrier_row_ledger.csv.gz",compress="gzip",na="")
fwrite(e[,.(records=.N,distinct_stays=uniqueN(stay_id),unquantifiable=sum(!valid),
             total_recorded_carrier_l=sum(ml_window,na.rm=TRUE)/1000),by=.(itemid,label)][order(-records)],
       "audit/carrier_products.csv")
fwrite(c[,.(n=.N,icu_deaths=sum(icu_death),carrier_positive=sum(carrier_ml>0),unquantifiable=sum(is.na(including_carrier_ml)),
             n_eligible=sum(!is.na(including_carrier_ml)),carrier_median_l=median(carrier_ml)/1000,
             median_combined_l=median(including_carrier_ml,na.rm=TRUE)/1000)],"audit/carrier_availability.csv")
saveRDS(c,"private/volume_including_carrier.rds",compress="gzip")
writeLines(paste("RSTUDIO",Sys.getenv("RSTUDIO",unset="0")),"audit/EXPOSURE_R_execution.txt")
