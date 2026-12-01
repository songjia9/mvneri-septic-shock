# eICU external validation windows for the new orders-based 2,237-person cohort.
# Uses the chosen true first positive infusion as tv, not the shock-window boundary.
base <- "/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6"
ix <- read.csv(file.path(base,"outcomes_index.csv"), stringsAsFactors=FALSE)
v <- read.csv(file.path(base,"vitals_hourly.csv"), stringsAsFactors=FALSE)
p <- read.csv(file.path(base,"pressor_hourly.csv"), stringsAsFactors=FALSE)
s <- read.csv(file.path(base,"sustained_pressor.csv"), stringsAsFactors=FALSE)
stopifnot(nrow(ix)==2235L, !anyDuplicated(ix$patientunitstayid),
          nrow(v)==2235L*24L, nrow(p)==nrow(v), nrow(s)==nrow(ix))
hour <- merge(v,p,by=c("patientunitstayid","hr"),sort=FALSE)
hour <- merge(hour,ix[,c("patientunitstayid","tv_offset","unitdischargeoffset")],
              by="patientunitstayid",sort=FALSE)
stopifnot(nrow(hour)==nrow(v),!anyDuplicated(hour[c("patientunitstayid","hr")]))
hour <- hour[order(hour$patientunitstayid,hour$hr),]
hour$nee <- hour$ne+hour$epi+hour$phe/10+hour$dop/100+2.5*hour$vaso
hour$after_icu_exit <- hour$tv_offset+60*hour$hr >= hour$unitdischargeoffset
hour$valid <- hour$nee_computable==1 & !hour$after_icu_exit &
              !is.na(hour$dap) & hour$dap>=20 & hour$dap<=120 &
              !is.na(hour$hr_med) & hour$hr_med>=30 & hour$hr_med<=200 &
              is.finite(hour$nee) & hour$nee>0
hour$mvneri <- ifelse(hour$valid,hour$dap/(hour$nee*hour$hr_med),NA_real_)
hour$window <- hour$hr%/%2+1L
write.csv(hour,file.path(base,"hourly_mvneri.csv"),row.names=FALSE,na="")
med <- aggregate(mvneri~patientunitstayid+window,hour,
                 FUN=function(z) if(all(is.na(z))) NA_real_ else median(z,na.rm=TRUE),
                 na.action=na.pass)
minv <- aggregate(mvneri~patientunitstayid+window,hour,
                  FUN=function(z) if(all(is.na(z))) NA_real_ else min(z,na.rm=TRUE),
                  na.action=na.pass)
names(minv)[3] <- "minimum"
long <- merge(med,minv,by=c("patientunitstayid","window"),sort=FALSE)
names(long)[3] <- "median"
long$y <- log10(long$median+0.1)
write.csv(long,file.path(base,"mvneri_windows_long_all.csv"),row.names=FALSE,na="")
wide <- ix
for(j in 1:12){
  row <- long[long$window==j,c("patientunitstayid","median","minimum")]
  names(row)[2:3] <- sprintf("w%02d_%s",j,c("med","min"))
  wide <- merge(wide,row,by="patientunitstayid",all.x=TRUE,sort=FALSE)
}
wide <- merge(wide,s,by="patientunitstayid",all.x=TRUE,sort=FALSE)
wide <- wide[order(wide$patientunitstayid),]
med_cols <- sprintf("w%02d_med",1:12)
wide$w_valid_n <- rowSums(!is.na(wide[med_cols]))
wide$trajectory_eligible <- as.integer(wide$w_valid_n>=6 & wide$sustained_12h==1)
stopifnot(nrow(wide)==2235L,!anyDuplicated(wide$patientunitstayid),
          all(wide$w_valid_n>=0 & wide$w_valid_n<=12))
write.csv(wide,file.path(base,"mvneri_windows_all.csv"),row.names=FALSE,na="")
write.csv(wide[wide$trajectory_eligible==1,],
          file.path(base,"trajectory_eligible.csv"),row.names=FALSE,na="")
cat(sprintf("indexed=%d; sustained12=%d; windows6=%d; trajectory=%d; landmark=%d; trajectory_and_landmark=%d\n",
            nrow(wide),sum(wide$sustained_12h==1),sum(wide$w_valid_n>=6),
            sum(wide$trajectory_eligible),sum(wide$landmark_in_icu==1),
            sum(wide$trajectory_eligible==1 & wide$landmark_in_icu==1)))
cat("valid window count distribution:\n")
print(table(wide$w_valid_n))
cat("hourly mVNERi distribution:\n")
print(quantile(hour$mvneri,c(0.01,0.25,0.5,0.75,0.99),na.rm=TRUE))
cat("unknown hospital mortality among trajectory landmark:",
    sum(is.na(wide$hospital_death) & wide$trajectory_eligible==1 & wide$landmark_in_icu==1),"\n")
