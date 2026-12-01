local({
  scripts <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/scripts"
  sys.source(file.path(scripts,"setup.R"),envir=environment())
  sys.source("修改_1/R1-M2_C4参照与构念核查/scripts/refit_firth_helpers.R",envir=environment())
  suppressPackageStartupMessages(library(mice))
  work <- file.path(private,"Figure_3_4")
  read_private <- function(n) fread(file.path(work,n),data.table=FALSE)
  levels4 <- c("C4","C1","C2","C3","C5","C6")
  infect <- c("lung","abdominal","urinary","bloodstream","other","unknown")
  numeric_core <- c("age","sofa_non_cv","baseline_lactate","map_mmhg")
  clip <- function(d,fields,label) {
    cuts <- lapply(fields,function(v) {
      q <- quantile(d[[v]],c(.01,.99),na.rm=TRUE,names=FALSE)
      d[[v]] <<- pmax(q[1],pmin(d[[v]],q[2]))
      data.table(variable=v,p01=q[1],p99=q[2])
    })
    pub(rbindlist(cuts),paste0("Figure_4_",label,"_winsor_cutpoints"))
    d
  }
  prep <- function(d,sex_var="gender") {
    d$trajectory_class <- factor(d$trajectory_class,levels=levels4)
    d[[sex_var]] <- factor(d[[sex_var]],levels=c("F","M"))
    if("infection_site" %in% names(d)) d$infection_site <- factor(d$infection_site,levels=infect)
    d$age10 <- d$age/10
    d$map10 <- d$map_mmhg/10
    if("fluid_balance_ml" %in% names(d)) d$fluid_l <- d$fluid_balance_ml/1000
    stopifnot(!anyNA(d$trajectory_class),!anyNA(d[[sex_var]]))
    d
  }
  impute_pmm <- function(predictors,targets,seed,database) {
    method <- setNames(rep("",ncol(predictors)),names(predictors))
    method[targets] <- "pmm"
    mat <- matrix(0,ncol(predictors),ncol(predictors),
                  dimnames=list(names(predictors),names(predictors)))
    for(v in targets) mat[v,setdiff(names(predictors),v)] <- 1
    stopifnot(all(colMeans(is.na(predictors))<=.4),anyNA(predictors[targets]),
      !anyNA(predictors[setdiff(names(predictors),targets)]))
    imp <- mice(predictors,m=10L,maxit=10L,method=method,predictorMatrix=mat,
                seed=seed,printFlag=FALSE)
    if(!is.null(imp$loggedEvents)) pub(as.data.table(imp$loggedEvents),paste0("Figure_4_",database,"_imputation_diagnostics"))
    list(imp=imp,draws=lapply(1:10,function(i) complete(imp,action=i)))
  }
  pool_one <- function(fits,d,n,e,database,endpoint,model,firth) {
    terms <- names(coef(fits[[1]]))
    stopifnot(all(vapply(fits,function(x) identical(names(coef(x)),terms),logical(1))),
              setequal(sub("^trajectory_class","",grep("^trajectory_class",terms,value=TRUE)),levels4[-1L]))
    rows <- rbindlist(lapply(terms,function(term) {
      q <- vapply(fits,function(f) unname(coef(f)[term]),numeric(1))
      u <- vapply(fits,function(f) unname(vcov(f)[term,term]),numeric(1))
      if(length(fits)>1L) {
        p <- mice::pool.scalar(q,u,n=n,k=length(terms))
        beta <- p$qbar
        se <- sqrt(p$t)
        df <- p$df
      } else {
        beta <- q[1]
        se <- sqrt(u[1])
        df <- Inf
      }
      crit <- qt(.975,df)
      data.table(database=database,outcome=endpoint,model=model,term=term,n=n,events=e,
        estimate=beta,OR=exp(beta),lower=exp(beta-crit*se),upper=exp(beta+crit*se),
        p_value=2*pt(-abs(beta/se),df),method=if(firth) "Firth logistic" else "Ordinary logistic",
        ci_method=if(length(fits)>1L) "Rubin pooled Wald" else "Wald")
    }))
    rows <- rows[grepl("^trajectory_class",term)]
    if(firth && length(fits)==1L) {
      f <- fits[[1]]
      i <- match(rows$term,terms)
      rows[, `:=`(lower=exp(f$ci.lower[i]),upper=exp(f$ci.upper[i]),p_value=f$prob[i],
                  ci_method="Penalized profile likelihood")]
    }
    if(firth && length(fits)>1L) {
      cp <- withCallingHandlers(logistf::CLIP.confint(obj=fits,variable=rows$term,data=d,
         control=logistf::logistf.control(maxit=1000)),warning=function(w)stop(conditionMessage(w)))
      stopifnot(identical(as.character(cp$variable),rows$term))
      rows[, `:=`(estimate=cp$estimate,OR=exp(cp$estimate),lower=exp(cp$ci[,1]),upper=exp(cp$ci[,2]),
                  p_value=cp$pvalue,ci_method="CLIP pooled penalized profiles")]
    }
    rows[,class:=sub("^trajectory_class","",term)]
    rows
  }
  fit_model <- function(ds,response,rhs,database,ep,model,use_firth) {
    n <- nrow(ds[[1]])
    e <- sum(ds[[1]][[response]])
    fm <- as.formula(paste(response,"~",rhs))
    vars <- all.vars(fm)
    stopifnot(all(vapply(ds,function(d) identical(d[[response]],ds[[1]][[response]]) &&
      identical(d$trajectory_class,ds[[1]]$trajectory_class) && all(complete.cases(d[,vars,drop=FALSE])),
      logical(1))))
    fitted <- lapply(ds,function(d) {
      if(use_firth) return(firth_fit(fm,d))
      f <- glm(fm,data=d,family=binomial())
      stopifnot(isTRUE(f$converged),all(is.finite(coef(f))),all(is.finite(vcov(f))))
      f
    })
    cat(database,ep,model,"n",n,"events",e,"estimating intervals\n")
    flush.console()
    pool_one(fitted,ds,n,e,database,ep,model,use_firth)
  }
  covars <- "trajectory_class + age10 + gender + sofa_non_cv + baseline_lactate + map10"
  f_m <- c(Model1="trajectory_class",Model2=covars,
    Model3=paste(covars,"+ charlson + infection_site + fluid_l"))
  f_e <- c(Model1="trajectory_class",Model2=covars,
    Model3=paste(covars,"+ charlson + infection_site"))
  mr <- prep(read_private("MIMIC_landmark.csv"))
  mi <- lapply(1:10,function(i) prep(read_private(sprintf("MIMIC_imp%02d.csv",i))))
  stopifnot(all(vapply(mi,function(d) identical(d$stay_id,mr$stay_id) &&
    identical(d$trajectory_class,mr$trajectory_class),logical(1))))
  er <- prep(clip(read_private("eICU_landmark.csv"),c(numeric_core,"charlson"),"eICU"))
  vars_e <- c("trajectory_class","age","gender","sofa_non_cv","baseline_lactate","map_mmhg",
    "infection_site","icu_death","icu_time_days","charlson")
  pe <- er[vars_e]
  pe$trajectory_class <- relevel(pe$trajectory_class,ref="C5")
  pe$icu_death <- factor(pe$icu_death,levels=0:1)
  pe$hospital_death_for_impute <- factor(ifelse(is.na(er$hospital_death),0,er$hospital_death),levels=0:1)
  pe$hospital_death_known <- factor(as.integer(!is.na(er$hospital_death)),levels=0:1)
  ev <- c("sofa_non_cv","baseline_lactate","map_mmhg")
  ei <- lapply(impute_pmm(pe,ev,20261016L,"eICU")$draws,function(x) {
    d <- er
    d[ev] <- x[ev]
    prep(d)
  })
  eh <- with(er,!is.na(hospital_death)&hosp_time_days>0&hospital_time_conflict==0)
  stopifnot(!anyNA(eh),sum(eh)==560L)
  hr <- prep(clip(read_private("HiRID_trajectory.csv"),numeric_core,"HiRID"),"sex")
  hr <- hr[!is.na(hr$icu_death),]
  vars_h <- c("trajectory_class","age10","sex","sofa_non_cv","baseline_lactate","map10","icu_death")
  ph <- hr[vars_h]
  ph$trajectory_class <- relevel(ph$trajectory_class,ref="C5")
  hi <- lapply(impute_pmm(ph,"sofa_non_cv",20261016L,"HiRID")$draws,function(d) {
    d$trajectory_class <- factor(d$trajectory_class,levels=levels4)
    d
  })
  counts <- rbindlist(list(
    as.data.table(mr)[,.(database="MIMIC-IV",outcome="icu",n=.N,deaths=sum(icu_death)),by=trajectory_class],
    as.data.table(mr)[,.(database="MIMIC-IV",outcome="hospital",n=.N,deaths=sum(hosp_death)),by=trajectory_class],
    as.data.table(er)[,.(database="eICU-CRD",outcome="icu",n=.N,deaths=sum(icu_death)),by=trajectory_class],
    as.data.table(er)[eh,.(database="eICU-CRD",outcome="hospital",n=.N,deaths=sum(hospital_death)),by=trajectory_class],
    as.data.table(hr)[,.(database="HiRID",outcome="icu",n=.N,deaths=sum(icu_death)),by=trajectory_class]
  ))
  pub(counts,"Figure_4_landmark_class_counts")
  rows <- list()
  for(ep in c("icu","hospital")) {
    response_m <- if(ep=="icu") "icu_death" else "hosp_death"
    response_e <- if(ep=="icu") "icu_death" else "hospital_death"
    for(md in names(f_m)) {
      if(md=="Model1") {
        m_parts <- list(mr)
        e_parts <- list(er)
      } else {
        m_parts <- mi
        e_parts <- ei
      }
      rows[[length(rows)+1L]] <- fit_model(m_parts,response_m,f_m[[md]],"MIMIC-IV v3.1",ep,md,md!="Model1")
      if(ep=="hospital") e_parts <- lapply(e_parts,function(d) d[eh,])
      rows[[length(rows)+1L]] <- fit_model(e_parts,response_e,f_e[[md]],"eICU-CRD v2.0",ep,md,TRUE)
    }
  }
  h1 <- fit_model(list(hr),"icu_death","trajectory_class","HiRID v1.1.1","icu","Model1",FALSE)
  h2 <- fit_model(hi,"icu_death",sub("gender","sex",covars),"HiRID v1.1.1","icu","Model2",FALSE)
  h3 <- copy(h2)[,model:="Model3"]
  z4 <- rbindlist(c(rows,list(h1,h2,h3)))
  stopifnot(nrow(z4)==75L,!anyDuplicated(z4,by=c("database","outcome","model","class")),
            setequal(z4$class,levels4[-1L]),all(is.finite(z4$lower)),all(is.finite(z4$upper)),
            all(z4$lower>0 & z4$lower<z4$OR & z4$OR<z4$upper))
  pub(z4,"Figure_4_OR_values_C4")
  cat("FIGURE 4 LOGISTIC MODELS COMPLETE IN RSTUDIO\n")
})
