local({
  scripts <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/scripts"
  sys.source(file.path(scripts,"setup.R"),envir=environment())
  suppressPackageStartupMessages(library(survival))
  release <- file.path(out,"V8更新_表1_图S1_S2_S4_S7")
  fig <- release
  audit <- file.path(release,"audit")
  dir.create(audit,recursive=TRUE,showWarnings=FALSE)

  models_code <- readLines(file.path(scripts,"Figure_4_models.R"))
  first <- grep("^  suppressPackageStartupMessages",models_code)
  end <- grep("^  hr <- prep",models_code)
  stopifnot(length(first)==1L,length(end)==1L,first<end)
  prep_code <- sub("Figure_4_","Figure_S4_",models_code[seq.int(first,end-1L)],fixed=TRUE)
  eval(parse(text=prep_code),envir=environment())

  pool <- function(fits, model, outcome, n, events, covariance=vcov, exp_scale=TRUE) {
    terms <- names(coef(fits[[1L]]))
    stopifnot(all(vapply(fits,function(f) identical(names(coef(f)),terms),logical(1))))
    b <- vapply(fits,coef,numeric(length(terms)))
    variances <- vapply(fits,function(f) diag(covariance(f)),numeric(length(terms)))
    results <- rbindlist(lapply(seq_along(terms),function(i) {
      q <- b[i,]
      u <- variances[i,]
      stopifnot(all(is.finite(q)),all(is.finite(u)),all(u>0))
      if(length(fits)>1L) {
        ps <- mice::pool.scalar(q,u,n=n,k=length(terms))
        estimate <- ps$qbar
        se <- sqrt(ps$t)
        df <- ps$df
      } else {
        estimate <- q[1L]
        se <- sqrt(u[1L])
        df <- Inf
      }
      half_width <- qt(.975,df)*se
      data.table(term=terms[i],model=model,outcome=outcome,n=n,events=events,
        estimate=estimate,conf_low=estimate-half_width,conf_high=estimate+half_width,
        p_value=2*pt(-abs(estimate/se),df),imputations=length(fits))
    }))
    if(exp_scale) results[, `:=`(ratio=exp(estimate),conf_low=exp(conf_low),conf_high=exp(conf_high))]
    results
  }

  conformance <- list()
  analysis <- function(raw, completed, forms, time_var, endpoint, n_expected, event_expected, database) {
    n <- nrow(raw)
    events <- sum(raw[[endpoint]])
    stopifnot(n==n_expected,events==event_expected,all(raw[[time_var]]>0),
      all(vapply(completed,function(d) identical(d$trajectory_class,raw$trajectory_class) &&
        identical(d[[endpoint]],raw[[endpoint]]) && identical(d[[time_var]],raw[[time_var]]),logical(1))))
    results <- lapply(names(forms),function(model) {
      ds <- if(model=="Model1") list(raw) else completed
      formula <- as.formula(paste0("Surv(",time_var,",",endpoint,") ~ ",forms[[model]]))
      fits <- lapply(seq_along(ds),function(i) {
        warnings <- character()
        fit <- withCallingHandlers(coxph(formula,data=ds[[i]],ties="efron",x=TRUE,na.action=na.fail),
          warning=function(w) {
            warnings <<- c(warnings,conditionMessage(w))
            invokeRestart("muffleWarning")
          })
        if(length(warnings)) conformance[[length(conformance)+1L]] <<-
          data.table(database=database,endpoint=endpoint,model=model,imputation=i,warning=warnings)
        fit
      })
      estimate <- pool(fits,model,endpoint,n,events)
      diagnostic_fits <- if(model=="Model1" && database=="MIMIC-IV") rep(fits,length(completed)) else fits
      ph <- rbindlist(lapply(seq_along(diagnostic_fits),function(i) {
        z <- cox.zph(diagnostic_fits[[i]],transform="km",terms=TRUE)$table
        data.table(term=rownames(z),chisq=z[,"chisq"],df=z[,"df"],p_value=z[,"p"],
          outcome=endpoint,model=model,imputation=if(model=="Model1") 0L else i,n=n,events=events)
      }))
      list(estimate=estimate,ph=ph)
    })
    list(estimates=rbindlist(lapply(results,`[[`,"estimate")),
         diagnostics=rbindlist(lapply(results,`[[`,"ph")))
  }

  mh <- mr$hosp_time_valid==1L
  m_sets <- list(ICU=list(raw=mr,draws=mi,y="icu_death",t="icu_time_days",n=4540L,events=1123L),
    Hospital=list(raw=mr[mh,],draws=lapply(mi,function(d) d[mh,]),y="hosp_death",t="hosp_time_days",n=4539L,events=1366L))
  e_sets <- list(ICU=list(raw=er,draws=ei,y="icu_death",t="icu_time_days",n=576L,events=166L),
    Hospital=list(raw=er[eh,],draws=lapply(ei,function(d) d[eh,]),y="hospital_death",t="hosp_time_days",n=560L,events=205L))
  fit_endpoints <- function(sets,forms,database) {
    lapply(sets,function(x) analysis(x$raw,x$draws,forms,x$t,x$y,x$n,x$events,database))
  }
  mimic <- fit_endpoints(m_sets,f_m,"MIMIC-IV")
  eicu <- fit_endpoints(e_sets,f_e,"eICU")
  if(length(conformance)) pub(rbindlist(conformance),"Figure_S4_Cox_fit_warnings")
  pub(as.data.table(er)[,.(n=.N,icu_deaths=sum(icu_death)),by=infection_site],
      "Figure_S4_eICU_ICU_infection_counts")
  combined <- function(fits, name) rbindlist(lapply(fits,`[[`,name))
  m <- combined(mimic,"estimates")
  e <- combined(eicu,"estimates")
  m[, `:=`(analysis="main",kind="cox")]
  pub(m,"Figure_S4_MIMIC_cox_all_coefficients")
  pub(e,"Figure_S4_eICU_cox_all_coefficients")
  pub(m[grepl("^trajectory_class",term)],"Figure_S4_MIMIC_cox")
  e <- e[grepl("^trajectory_class",term),
         .(outcome=ifelse(outcome=="icu_death","icu","hospital"),model,term,n,events,
           HR=ratio,lower_95=conf_low,upper_95=conf_high,p_value)]
  pub(e,"Figure_S4_eICU_cox")
  pub(combined(mimic,"diagnostics"),"Figure_S4_MIMIC_PH")
  pub(combined(eicu,"diagnostics"),"Figure_S4_eICU_PH")

  rmst <- rbindlist(lapply(names(m_sets),function(endpoint) {
    a <- m_sets[[endpoint]]
    tau <- if(endpoint=="ICU") 14 else 30
    formula <- as.formula(paste0("Surv(",a$t,",",a$y,") ~ trajectory_class"))
    group_fit <- survfit(formula,data=a$raw,model=TRUE)
    pseudo_value <- as.numeric(pseudo(group_fit,times=tau,type="RMST"))
    stopifnot(length(pseudo_value)==a$n,all(is.finite(pseudo_value)))
    fit_formula <- as.formula(paste("rmst_pseudo ~",f_m[["Model3"]]))
    fits <- lapply(a$draws,function(d) {
      d$rmst_pseudo <- pseudo_value
      lm(fit_formula,data=d,na.action=na.fail)
    })
    result <- pool(fits,"Model3",a$y,a$n,a$events,
                   covariance=function(f) sandwich::vcovHC(f,type="HC3"),exp_scale=FALSE)
    result[grepl("^trajectory_class",term),tau_days:=tau][grepl("^trajectory_class",term)]
  }))
  stopifnot(nrow(rmst)==10L)
  pub(rmst,"Figure_S4_MIMIC_RMST")

  mr$icu_status <- factor(ifelse(mr$icu_death==1L,1L,2L),levels=0:2,
    labels=c("Censor","ICU death","Live ICU discharge"))
  aj <- survfit(Surv(icu_time_days,icu_status)~trajectory_class,data=mr)
  class <- sub("trajectory_class=","",rep(names(aj$strata),aj$strata))
  stopifnot(identical(aj$states,c("(s0)","ICU death","Live ICU discharge")))
  risk <- if(is.null(dim(aj$n.risk))) aj$n.risk else aj$n.risk[,1L]
  cif <- data.table(class=class,time_days=aj$time,cif=aj$pstate[,2L],n_risk=risk)
  cif <- rbind(data.table(class=class_levels,time_days=0,cif=0,
                         n_risk=as.numeric(table(factor(mr$trajectory_class,levels=class_levels)))),cif)
  setorder(cif,class,time_days)
  stopifnot(all(cif$cif>=0 & cif$cif<=1),all(cif[,all(diff(cif)>=-1e-10),by=class]$V1))
  pub(cif,"Figure_S4_MIMIC_competing_risk_CIF")

  sources <- setNames(file.path(audit,paste0("Figure_S4_",c("MIMIC_cox","eICU_cox","MIMIC_PH",
                      "MIMIC_RMST","MIMIC_competing_risk_CIF"),".csv")),c("mimic","eicu","ph","rmst","cif"))
  rd <- function(p) fread(p,na.strings=c("","NA","NaN"))
  save_plot <- save_fig
  hashes <- tools::md5sum(sources)
  template <- readLines(file.path(manuscript,"scripts/plot_supplement_S4.R"))
  a <- grep("^  # Cox estimates",template)
  b <- grep("^  stopifnot\\(identical\\(hashes",template)
  stopifnot(length(a)==1L,length(b)==1L,a<b)
  template <- template[seq.int(a,b-1L)]
  template <- template[!grepl("^  if\\(forest_only\\)",template)]
  replace <- function(old,new) template <<- sub(old,new,template,fixed=TRUE)
  replace("c('C1','C2','C3','C4','C6')","c('C1','C2','C3','C5','C6')")
  replace("4547L","4540L")
  replace("4546L","4539L")
  replace("925L","576L")
  replace("896L","560L")
  replace("if(min(z$lower)>=.04) .04 else 10^floor(log10(min(z$lower)))","min(z$lower)*.85")
  replace("if(max(z$upper)<=60) 60 else 10^ceiling(log10(max(z$upper)))","max(1.25,max(z$upper)*1.12)")
  replace("c(.01,.05,.2,1,5,20,50,100,200,500)","c(.01,.02,.03,.05,.1,.2,.5,1,2,5,10,20,50)")
  replace("Reference: C5","Reference: C4")
  replace("versus C5","versus C4")
  replace("ylim=c(0,.5)","ylim=c(0,max(.5,ceiling(10*max(cif[time_days<=14,cif]))/10))")
  eval(parse(text=template),envir=environment())
  stopifnot(identical(hashes,tools::md5sum(sources)))
  writeLines(c("RStudio run. Cox/PH: MIMIC-IV and eICU, 24-hour landmark, C4 reference.",
    "RMST and Aalen–Johansen cumulative incidence: MIMIC-IV, 24-hour landmark.",
    "Model adjustment sets and imputations match the new-cohort Figure 4 workflow.",
    "The diagnostic figure repeats the identical unadjusted MIMIC model (imputation 0) for the V8 display.",
    "eICU ICU Model 3: the bloodstream infection term had zero ICU deaths and a convergence warning.",
    "The V8 adjustment set was retained. Interpret the corresponding trajectory estimates with caution.",
    capture.output(sessionInfo())),file.path(audit,"Figure_S4_RStudio_receipt.txt"))
  cat("FIGURE S4 COMPLETE IN RSTUDIO\n")
})
