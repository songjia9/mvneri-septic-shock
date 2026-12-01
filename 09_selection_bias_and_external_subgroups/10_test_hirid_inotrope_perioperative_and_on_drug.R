source("修改_1/B1-2_选择偏倚与中心聚类_20261128/scripts/common.R")
suppressPackageStartupMessages(library(lcmm))
arch <- pre("HiRID")
H <- fread(file.path(ref,"HiRID_posterior.csv"))
w <- fread(file.path(ref,"HiRID_LCMM_input.csv"))
h <- fread("修改_1/R1-M2_mVNERi三库重算/private/HiRID_hourly.csv")[id %in% H$id]
full <- fread(file.path(fig,"HiRID_trajectory.csv"),select=c("patientid","icu_death"))
stopifnot(nrow(H)==1877L,nrow(arch$raw)==1563L)
drug <- fread(work("hirid_inotrope_protamine.csv"))
setnames(drug,"patientid","id")
drug <- drug[bitwAnd(recordstatus,34L)==0L]
signals <- drug[is.finite(givendose) & givendose>0,.(id,pharmaid,sec)]
peri <- signals[pharmaid==1000494L,unique(id)]
any_drug <- signals[pharmaid %in% c(426L,1000441L) & sec>=0 & sec<=86400,unique(id)]
dob <- signals[pharmaid==426L & sec>=0 & sec<=86400,unique(id)]
mil <- signals[pharmaid==1000441L & sec>=0 & sec<=86400,unique(id)]
x <- drug[pharmaid %in% c(426L,1000441L) & infusionid>0L &
            tolower(route) %chin% c("cv-inf","iv-inf") & is.finite(givendose) & givendose>=0]
setorder(x,id,pharmaid,infusionid,sec)
x[, `:=`(s=shift(sec),previous_status=shift(recordstatus)),by=.(id,pharmaid,infusionid)]
iv <- x[givendose>0 & sec>s & sec-s<=3600 &
    bitwAnd(previous_status,256L)==0L & bitwAnd(recordstatus,4L)==0L,
    .(id,s=pmax(0,s),en=pmin(sec,86400))][en>s]
ivh <- iv[,.(hour=seq.int(floor(s/3600),floor((en-.000001)/3600))),by=.(id,s,en)]
ion <- unique(ivh[,.(id,hour)])
vason <- unique(h[is.finite(nee_on) & nee_on>0,.(id,hour)])
duration <- unique(rbind(ion,vason))[,.(union_hours=.N),by=id]
duration[ion[,.N,by=id],on="id",ino_hours:=i.N]
duration[is.na(ino_hours),ino_hours:=0L]
duration[, share:=ino_hours/union_hours]
H[duration,on="id",`:=`(ino_hours=i.ino_hours,total_hours=i.union_hours,coverage=i.share)]
H[, `:=`(inotrope= id %in% any_drug | fcoalesce(ino_hours,0L)>0L,dobutamine=id %in% dob,milrinone=id %in% mil,
         dominant=fcoalesce(coverage,0) >= .5, perioperative=id %in% peri,
         in_landmark=id %in% arch$raw$id)]
H[full,on=.(id=patientid),icu_death:=i.icu_death]
pub(H[,.(n=.N,inotrope=sum(inotrope),dobutamine=sum(dobutamine),milrinone=sum(milrinone),
         dominant=sum(dominant),perioperative=sum(perioperative),both=sum(dominant & perioperative),
         either=sum(dominant | perioperative),both_any=sum(inotrope & perioperative),
         either_any=sum(inotrope | perioperative)),by=in_landmark],"HiRID_criterion_counts")
pub(H[,.(n=.N,inotrope=sum(inotrope),dominant=sum(dominant),perioperative=sum(perioperative),
          either=sum(dominant|perioperative)),by=.(display)],"HiRID_criterion_counts_by_class")
# Mixed windows are recomputed from the remaining positive-dose hours.
on <- h[state=="Valid on drug" & is.finite(mVNERi), .(value=median(mVNERi),on_hours=.N),by=.(id,t=hour%/%2L+1L)]
on[, y := log10(value+.1)]
valid <- w[n_on>0,.(id,t,n_on)]
stopifnot(nrow(on)==nrow(valid),on[valid,on=.(id,t),all(on_hours==i.n_on)],
          uniqueN(on$id)==1877L, min(on[,.N,by=id]$N)>=6L)
f <- readRDS(file.path(ref,"MIMIC-IV_selected_model.rds"))
score <- function(data) {
  p <- as.data.table(predictClass(f$fit, newdata=as.data.frame(data[,.(id,y,z=(t-6.5)/5.5)])))
  stopifnot(!anyDuplicated(p$id),setequal(p$id,data$id))
  p[,.(id,label=f$display_mapping[class])]
}
old <- score(w)
stopifnot(H[old,on="id",all(display==i.label)])
poz <- score(on)
H[poz,on="id",on_label:=i.label]
ari <- function(a) {
  choose2 <- function(x) x*(x-1)/2
  p <- sum(choose2(a)); r <- sum(choose2(rowSums(a))); c <- sum(choose2(colSums(a)))
  ex <- r*c/choose2(sum(a))
  (p-ex)/(.5*(r+c)-ex)
}
windows <- list(Primary=w, Exclude_dominance_or_perioperative=w, Exclude_any_inotrope_or_perioperative=w,
                On_only=on, On_only_excluded=on)
obs <- list(); mortality <- list(); effects <- list(); tests <- list(); flow <- list(); posterior <- list()
for(v in names(windows)) {
  g <- copy(H)
  if(v %chin% c("Exclude_dominance_or_perioperative","On_only_excluded")) g <- g[!(dominant|perioperative)]
  if(v=="Exclude_any_inotrope_or_perioperative") g <- g[!(inotrope|perioperative)]
  g[, label:=if(startsWith(v,"On_only")) on_label else display]
  ww <- windows[[v]][g[,.(id,label)],on="id",nomatch=0L]
  obs[[v]] <- ww[,.(observed_n=.N,median=median(value),q1=quantile(value,.25),q3=quantile(value,.75)),
                  by=.(label,t)][,variant:=v]
  tab <- table(g$display,g$label)
  gm <- g[in_landmark==TRUE]
  flow[[v]] <- data.table(variant=v,trajectory=nrow(g),known_outcome=sum(!is.na(g$icu_death)),
       icu_deaths=sum(g$icu_death,na.rm=TRUE),landmark=nrow(gm),landmark_deaths=sum(gm$icu_death),
       windows=nrow(ww),same=sum(g$display==g$label),agreement=mean(g$display==g$label),ARI=ari(tab))
  posterior[[v]] <- as.data.table(tab)[,variant:=v]
  mortality[[v]] <- rbind(g[,.(n=.N,known=sum(!is.na(icu_death)),deaths=sum(icu_death,na.rm=TRUE)),by=label][,sample:="Trajectory"],
    gm[,.(n=.N,known=.N,deaths=sum(icu_death)),by=label][,sample:="Landmark"])[,variant:=v]
  d <- arch$raw[gm[,.(id,label)],on="id"]
  d[,trajectory_class:=factor(paste0("C",label),levels=cl)]
  vars <- c("trajectory_class",arch$covars,"icu_death")
  fm <- reformulate(c("trajectory_class",arch$covars),"icu_death")
  inputs <- as.data.frame(d[,..vars])
  miss <- names(which(colSums(is.na(inputs))>0L))
  if(length(miss)) {
    method <- setNames(ifelse(names(inputs) %in% miss,"pmm",""),names(inputs))
    mat <- make.predictorMatrix(inputs)
    mat[!rownames(mat) %in% miss,] <- 0L
    imputed <- mice(inputs,m=10L,maxit=10L,method=method,predictorMatrix=mat,
                     seed=20261016L,printFlag=FALSE)
    ds <- lapply(seq_len(10L),function(i) complete(imputed,i))
  } else ds <- list(inputs)
  fits <- lapply(ds,function(dat) glm(fm,dat,family=binomial()))
  terms <- grep("^trajectory_class",names(coef(fits[[1]])),value=TRUE)
  effects[[v]] <- fit_effects(fits,nrow(d),sum(d$icu_death),terms)[,variant:=v]
  tests[[v]] <- global_wald(fits,terms)[,variant:=v]
}
results <- rbindlist(obs)
base <- results[variant=="Primary",.(label,t,full_median=median)]
comparison <- base[results,on=.(label,t)]
shapes <- comparison[,.(windows=.N,median_absolute_difference=median(abs(median-full_median)),
  spearman_time_shape=if(sd(median)>0&&sd(full_median)>0) cor(median,full_median,method="spearman") else NA_real_,
  first=median[t==1],last=median[t==12]),by=.(variant,label)]
pub(rbindlist(flow),"HiRID_sensitivity_flow")
pub(rbindlist(posterior),"HiRID_sensitivity_transitions")
pub(rbindlist(mortality)[,rate:=deaths/known],"HiRID_sensitivity_crude_mortality")
pub(rbindlist(effects),"HiRID_sensitivity_adjusted_OR")
pub(rbindlist(tests),"HiRID_sensitivity_joint_test")
pub(comparison,"HiRID_sensitivity_window_medians")
pub(shapes,"HiRID_sensitivity_shapes")
