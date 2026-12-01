source("修改_1/B1-2_选择偏倚与中心聚类_20261128/scripts/common.R")
suppressPackageStartupMessages(library(logistf))
m <- pre("MIMIC")
site <- fread(file.path(fig,"MIMIC_landmark.csv"),select=c("stay_id","infection_site"))
admit <- fread(work("mimic_specialty_lactate.csv"),select=c("stay_id","first_careunit"))
strict <- fread("修改_1/V14_地标前协变量修正_20261128/private/culture_mimic.csv",
                select=c("stay_id","infection_site"))
setnames(strict,"infection_site","bounded_site")
source <- merge(merge(site,admit,by="stay_id"),strict,by="stay_id")
source[, site_group:=factor(fifelse(infection_site=="unknown","Unknown","Recorded"),
                           levels=c("Unknown","Recorded"))]
source[, unit_group:=fcase(first_careunit=="Medical Intensive Care Unit (MICU)","MICU",
  first_careunit %chin% c("Cardiac Vascular Intensive Care Unit (CVICU)",
    "Surgical Intensive Care Unit (SICU)","Trauma SICU (TSICU)",
    "Neuro Surgical Intensive Care Unit (Neuro SICU)"),"Surgical or cardiac surgical",
  default="Other or mixed")]
source[, unit_group:=factor(unit_group, levels=c("MICU","Surgical or cardiac surgical","Other or mixed"))]
stopifnot(nrow(source)==4540L,!anyDuplicated(source$stay_id))
d0 <- source[m$raw,on="stay_id"]
pub(d0[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death)),by=.(first_careunit,unit_group)],"MIMIC_unit_composition")
pub(d0[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death)),by=.(infection_site)],"MIMIC_legacy_infection_composition")
pub(d0[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death)),by=.(bounded_site)],"MIMIC_strict_culture_composition")
groups <- lapply(c("site_group","unit_group"),function(v) levels(d0[[v]])[1:2])
names(groups) <- c("site_group","unit_group")
sets <- lapply(m$baseline,function(x) source[x,on="stay_id"])
out <- list(); joint <- list(); counts <- list()
for(group in names(groups)) {
  counts[[group]] <- d0[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death)),
                       by=.(stratum=get(group),trajectory_class)][,axis:=group]
  for(ep in c("ICU","Hospital")) for(method in c("Firth logistic","Cox")) {
    y <- if(ep=="ICU") "icu_death" else "hosp_death"
    tm <- if(ep=="ICU") "icu_time_days" else "hosp_time_days"
    lhs <- if(method=="Cox") sprintf("Surv(%s,%s)",tm,y) else y
    ok <- lapply(sets,function(z) {
      z <- z[get(group) %chin% groups[[group]]]
      if(method=="Cox" && ep=="Hospital") z <- z[hosp_time_valid==1L]
      z[,(group):=droplevels(get(group))]
      z
    })
    fs <- function(fm, data) {
      if(method=="Cox") return(coxph(fm,data,ties="efron"))
      logistf(fm,data,pl=FALSE,control=logistf.control(maxit=1000))
    }
    interaction <- reformulate(c(paste("trajectory_class *",group),m$covars),lhs)
    int <- lapply(ok,fs,fm=interaction)
    terms <- grep("^trajectory_class.*:",names(coef(int[[1L]])),value=TRUE)
    stopifnot(length(terms)==5L)
    joint[[length(joint)+1L]] <- global_wald(int,terms)[,`:=`(axis=group,
          endpoint=ep,method=method,n=nrow(ok[[1]]),events=sum(ok[[1]][[y]]))]
    for(g in groups[[group]]) {
      ds <- lapply(ok,function(d) d[get(group)==g])
      f <- reformulate(c("trajectory_class",m$covars),lhs)
      fitted <- lapply(ds,fs,fm=f)
      n <- nrow(ds[[1]]); e <- sum(ds[[1]][[y]])
      out[[length(out)+1L]] <- fit_effects(fitted,n,e)[,`:=`(axis=group,stratum=g,endpoint=ep,method=method)]
      joint[[length(joint)+1L]] <- global_wald(fitted,grep("^trajectory_class",names(coef(fitted[[1]])),value=TRUE))[
           ,`:=`(axis=group,stratum=g,endpoint=ep,method=method,n=n,events=e)]
    }
  }
}
pub(rbindlist(out),"MIMIC_subgroup_class_effects")
pub(rbindlist(joint,fill=TRUE),"MIMIC_subgroup_joint_tests")
pub(rbindlist(counts),"MIMIC_subgroup_crude_deaths")
