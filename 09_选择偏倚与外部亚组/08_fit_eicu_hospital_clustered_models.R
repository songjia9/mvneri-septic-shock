source("修改_1/B1-2_选择偏倚与中心聚类_20261128/scripts/common.R")
suppressPackageStartupMessages(library(lme4))
e <- pre("eICU")
lookup <- fread(work("eicu_hospitals_sofa.csv"),select=c("patientunitstayid","hospitalid"))
setnames(lookup,"patientunitstayid","id")
source <- fread("数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/outcomes_index.csv",
                select=c("patientunitstayid","icu_death","hospital_death"))
setnames(source,"patientunitstayid","id")
tr <- source[lookup[data.table(id=source_ids("eICU")),on="id"],on="id"]
lm <- lookup[e$raw,on="id"]
stopifnot(nrow(tr)==609L,nrow(lm)==576L,lm[hosp_time_valid==TRUE,.N]==560L,
          !anyNA(tr$hospitalid),!anyNA(lm$hospitalid),sum(lm$infection_site=="bloodstream")==1L,
          lm[infection_site=="bloodstream",icu_death]==0L)
pop <- list(Trajectory=tr, ICU_landmark=lm, Hospital_landmark=lm[hosp_time_valid==TRUE])
distribution <- list(); volume <- list(); iccs <- list()
for(nm in names(pop)) {
  p <- pop[[nm]]
  h <- p[, .(n=.N),by=hospitalid][order(-n,hospitalid)]
  q <- quantile(h$n,c(.25,.5,.75),names=FALSE)
  distribution[[nm]] <- data.table(population=nm,n=nrow(p),hospital_n=nrow(h),minimum=min(h$n),q1=q[1],median=q[2],
     q3=q[3],maximum=max(h$n),singleton=sum(h$n==1L),ge10=sum(h$n>=10L),patients_top_5=sum(head(h$n,5L)))
  volume[[nm]] <- h[,.N,by=n][,population:=nm]
  for(y in intersect(c("icu_death","hosp_death","hospital_death"),names(p))) {
    if(nm=="ICU_landmark" && y!="icu_death") next
    if(nm=="Hospital_landmark" && y!="hosp_death") next
    f <- glmer(reformulate("(1|hospitalid)",y),data=p[!is.na(get(y))],
               family=binomial(),nAGQ=10,control=glmerControl(optimizer="bobyqa"))
    var <- as.numeric(VarCorr(f)$hospitalid)
    iccs[[length(iccs)+1L]] <- data.table(population=nm,endpoint=y,outcome_known=nobs(f),
      deaths=sum(model.response(model.frame(f))),hospitals=nlevels(getME(f,"flist")$hospitalid),
      variance=var,icc=var/(var+pi^2/3),boundary=isSingular(f))
  }
}
pub(rbindlist(distribution),"eICU_hospital_distribution")
pub(rbindlist(volume),"eICU_hospital_volume_frequency")
pub(rbindlist(iccs),"eICU_outcome_ICC")
group_models <- list(Model1=character(),Model2=setdiff(e$covars,c("charlson","infection_site")),Model3=e$covars)
res <- list(); joint <- list(); ph <- list(); warning_rows <- list(); site_effects <- list()
for(ep in c("ICU","Hospital")) for(m in names(group_models)) {
  vars <- group_models[[m]]
  y <- if(ep=="ICU") "icu_death" else "hosp_death"
  t <- if(ep=="ICU") "icu_time_days" else "hosp_time_days"
  for(variant in if(m=="Model3") c("Original site","Bloodstream pooled in Other") else "Original site") {
    sets <- if(m=="Model1") list(e$raw) else e$baseline
    sets <- lapply(sets,function(z) {
      z <- lookup[z,on="id"]
      if(ep=="Hospital") z <- z[hosp_time_valid==TRUE]
      if(m=="Model3" && variant!="Original site") {
        z[, infection_site:=factor(fifelse(infection_site=="bloodstream","other",as.character(infection_site)))]
      }
      z
    })
    n <- nrow(sets[[1L]]); events <- sum(sets[[1L]][[y]])
    for(kind in c("Cox clustered","Cox ordinary","Logistic clustered")) {
      if(kind=="Logistic clustered" && m=="Model3" && variant=="Original site" && ep=="ICU") next
      fm <- reformulate(c("trajectory_class",vars),if(startsWith(kind,"Cox")) sprintf("Surv(%s,%s)",t,y) else y)
      w <- character()
      models <- lapply(sets,function(d) {
        withCallingHandlers({
          if(kind=="Cox clustered") coxph(fm,d,cluster=hospitalid,ties="efron",x=TRUE,model=TRUE)
          else if(kind=="Cox ordinary") coxph(fm,d,ties="efron",x=TRUE,model=TRUE)
          else glm(fm,d,family=binomial(),model=TRUE)
        },warning=function(s) {
          w <<- c(w,conditionMessage(s)); invokeRestart("muffleWarning")
        })
      })
      if(length(w)) warning_rows[[length(warning_rows)+1L]] <- data.table(model=m,endpoint=ep,
           variant=variant,method=kind,warning=unique(w),fits_with_warning=length(w))
      covs <- if(kind=="Logistic clustered") Map(function(f,d) sandwich::vcovCL(f,cluster=d$hospitalid,
                               type="HC1",cadjust=TRUE),models,sets) else lapply(models,vcov)
      terms <- grep("^trajectory_class",names(coef(models[[1L]])),value=TRUE)
      label <- list(model=m,endpoint=ep,variant=variant,method=kind,imputations=length(sets),
                    hospitals=uniqueN(sets[[1L]]$hospitalid))
      df <- if(kind=="Cox ordinary") NULL else label$hospitals-1L
      row <- fit_effects(models,n,events,terms,covs,complete_df=df)
      for(j in names(label)) set(row,j=j,value=label[[j]])
      res[[length(res)+1L]] <- row
      g <- global_wald(models,terms,covs,complete_df=df)[,`:=`(n=n,events=events)]
      for(j in names(label)) set(g,j=j,value=label[[j]])
      joint[[length(joint)+1L]] <- g
      if(kind=="Cox clustered" && m=="Model3" && variant!="Original site") {
        iterms <- grep("^infection_site",names(coef(models[[1L]])),value=TRUE)
        st <- fit_effects(models,n,events,iterms,covs,complete_df=df)
        for(j in names(label)) set(st,j=j,value=label[[j]])
        site_effects[[length(site_effects)+1L]] <- st
        ph[[length(ph)+1L]] <- rbindlist(lapply(seq_along(models),function(i) {
          q <- cox.zph(models[[i]])$table
          data.table(endpoint=ep,imputation=i,term=rownames(q),chisq=q[,"chisq"],df=q[,"df"],p=q[,"p"])
        }))
      }
    }
  }
}
pub(rbindlist(res),"eICU_cluster_class_effects")
pub(rbindlist(joint),"eICU_cluster_joint_tests")
pub(rbindlist(ph),"eICU_cluster_PH")
pub(rbindlist(warning_rows),"eICU_cluster_warnings")

pub(rbindlist(site_effects),"eICU_cluster_pooled_site_effects")
