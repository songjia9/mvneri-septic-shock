local({
  stopifnot(Sys.getenv("RSTUDIO")=="1")
  suppressPackageStartupMessages({library(data.table);library(mice);library(survival)})
  setDTthreads(1)
  out <- "修改_1/V15_地标联动核查_20261128"
  project <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
  sys.source("修改_1/R1-M2_C4参照与构念核查/scripts/refit_firth_helpers.R",envir=environment())
  rev <- "修改_1/V14_地标前协变量修正_20261128"
  adjusted <- c("classic_vneri","early48","posterior_ge_08","ge10","kotani7","v8_frozen","arterial","c005","strict40")
  if (!isTRUE(getOption("v15.include_strict", TRUE))) adjusted <- setdiff(adjusted, "strict40")
  classes <- c("C4","C1","C2","C3","C5","C6")
  endpoints <- c("icu_death","hosp_death")
  forms <- c(Model1="trajectory_class",
             Model2="trajectory_class + age10 + gender + sofa_non_cv + baseline_lactate + map10",
             Model3="trajectory_class + age10 + gender + sofa_non_cv + baseline_lactate + map10 + charlson + fluid_l")
  stamp <- function(...) {
    s <- paste(format(Sys.time(),"%T"),...)
    cat(s,"\n");flush.console()
    cat(s,"\n",file=file.path(out,"private/sensitivity_progress.log"),append=TRUE)
  }
  prepare <- function(d){
    d <- as.data.frame(d)
    d$trajectory_class <- factor(d$trajectory_class,levels=classes)
    d$gender <- factor(d$gender,levels=c("F","M"))
    d$age10 <- d$age/10
    d$map10 <- d$map_mmhg/10
    d$fluid_l <- d$fluid_balance_ml/1000
    stopifnot(!anyNA(d$trajectory_class),!anyNA(d$gender))
    d
  }
  load <- function(a, file) prepare(fread(file.path(out, "private", a, file)))
  raw <- setNames(lapply(adjusted, function(a) load(a,"raw.csv")), adjusted)
  completed <- setNames(lapply(adjusted, function(a) {
    m <- if (a == "strict40") 40L else 10L
    lapply(seq_len(m), function(i) load(a, sprintf("imp%02d.csv",i)))
  }),adjusted)
  raw$main <- prepare(fread(file.path(rev,"private/main_mimic.csv")))
  main_sets <- lapply(1:10,function(i)prepare(fread(file.path(rev,"private",sprintf("main_mimic_imp%02d.csv",i)))))
  completed$main <- main_sets
  posts <- list(main=fread(file.path(dirname(project),"private/MIMIC-IV_posterior.csv")))
  weighted <- melt(posts$main[,c("id",paste0("p_C",1:6)),with=FALSE],
                   id.vars="id",variable.name="label",value.name="weight",variable.factor=FALSE)
  weighted <- weighted[weight>1e-8][, `:=`(stay_id=id,label=sub("^p_","",label))]
  expand <- function(d) {
    a <- weighted[as.data.table(d),on="stay_id",allow.cartesian=TRUE,nomatch=0L]
    a[,trajectory_class:=label]
    prepare(a)
  }
  raw$posterior_weighted <- expand(raw$main)
  completed$posterior_weighted <- lapply(main_sets,expand)
  stopifnot(uniqueN(raw$posterior_weighted$stay_id)==4540L)
  model_grid <- CJ(analysis=c("main",adjusted,"posterior_weighted"),outcome=endpoints,model=names(forms))
  model_grid[,kind:="logistic"]
  cox_ids <- c("main","v8_frozen","posterior_weighted","posterior_ge_08","arterial","c005","strict40")
  cox <- CJ(analysis=intersect(cox_ids,c("main","posterior_weighted",adjusted)),outcome=endpoints,model=names(forms))
  cox[,kind:="cox"]
  model_grid <- rbind(model_grid,cox)
  fit_one <- function(job) {
    a <- job$analysis; ep <- job$outcome; kind <- job$kind; model <- job$model
    scaled <- a=="posterior_weighted"
    draws <- if(model=="Model1") list(raw[[a]]) else completed[[a]]
    var <- if(ep=="icu_death") "icu_time_days" else "hosp_time_days"
    if(kind=="cox" && ep=="hosp_death") draws <- lapply(draws,function(d)d[d$hosp_time_valid==1L,])
    fm <- as.formula(paste(if(kind=="cox")sprintf("Surv(%s,%s)",var,ep) else ep,"~",forms[[model]]))
    np <- length(unique(draws[[1]]$stay_id))
    events <- sum(draws[[1]][[ep]][!duplicated(draws[[1]]$stay_id)])
    fits <- lapply(draws,function(d){
      stopifnot(all(complete.cases(d[all.vars(fm)])),all(classes %in% d$trajectory_class))
      if(kind=="cox") {
        if(scaled) coxph(fm,data=d,weights=weight,cluster=stay_id,robust=TRUE,
                         x=TRUE,y=TRUE,model=TRUE,ties="efron")
        else coxph(fm,data=d,x=TRUE,y=TRUE,model=TRUE,ties="efron")
      } else if(scaled) {
        f <- glm(fm,data=d,weights=weight,family=quasibinomial())
        attr(f,"cluster_vcov") <- sandwich::vcovCL(f,cluster=d$stay_id,type="HC0")
        f
      } else if(model=="Model1") glm(fm,data=d,family=binomial())
      else firth_fit(fm,d)
    })
    terms <- names(coef(fits[[1]]))
    stopifnot(all(vapply(fits,function(f)identical(names(coef(f)),terms)&&all(is.finite(coef(f))),logical(1))))
    use_firth <- inherits(fits[[1]],"logistf")
    par <- rbindlist(lapply(terms,function(k){
      q <- vapply(fits,function(f)unname(coef(f)[k]),numeric(1))
      u <- vapply(fits,function(f){
        V <- attr(f,"cluster_vcov")
        if(is.null(V))V <- vcov(f)
        unname(V[k,k])
      },numeric(1))
      if(length(fits)>1L){
        p <- pool.scalar(q,u,n=np,k=length(terms))
        beta <- p$qbar; se <- sqrt(p$t); df <- p$df
      } else {beta <- q;se <- sqrt(u);df <- Inf}
      crit <- qt(.975,df)
      data.table(term=k,estimate=beta,se=se,df=df,ratio=exp(beta),conf_low=exp(beta-crit*se),
                 conf_high=exp(beta+crit*se),p_value=2*pt(-abs(beta/se),df))
    }))
    if(use_firth){
      par <- as.data.table(firth_profile_pool(fits,par))
    } else {
      par[, `:=`(method=if(kind=="cox")if(scaled)"Cox, patient-clustered" else "Cox" else
                 if(scaled)"Posterior-weighted logistic, patient-clustered" else "Ordinary logistic",
                 ci_method=if(length(fits)>1L)"Wald / Rubin pooling" else "Wald")]
    }
    par[, `:=`(analysis=a,outcome=ep,kind=kind,model=model,n=np,events=events,
               imputations=length(fits),clustering=scaled)]
    fname <- file.path(out,"private",paste(a,kind,ep,model,sep="_"))
    if(kind=="cox"){
      diagnostics <- rbindlist(lapply(seq_along(fits),function(i){
        tab<-cox.zph(fits[[i]],transform="km")$table
        data.table(analysis=a,outcome=ep,kind=kind,model=model,imputation=i,term=rownames(tab),
                   chisq=tab[,1],df=tab[,2],p_value=tab[,3])
      }))
      fwrite(diagnostics,paste0(fname,"_PH.csv"))
    }
    fwrite(par,paste0(fname,".csv"))

    if(a=="strict40" && model!="Model1"){
      tms <- grep("^trajectory_class",terms,value=TRUE)
      stopifnot(length(tms)==5L)
      q <- lapply(fits,function(f) coef(f)[tms])
      u <- lapply(fits,function(f) vcov(f)[tms,tms,drop=FALSE])
      d1 <- mitml::testConstraints(qhat=q,uhat=u,constraints=tms,method="D1",df.com=np-length(terms))$test[1,]
      fwrite(data.table(outcome=ep,kind=kind,model=model,n=np,events=events,
                       F=d1[["F.value"]],df1=d1[["df1"]],df2=d1[["df2"]],p_value=d1[["P(>F)"]],RIV=d1[["RIV"]]),
             paste0(fname,"_D1.csv"))
    }
    stamp(a,kind,ep,model,np,events)
    par
  }
  register <- function(j) {
    job <- model_grid[j]
    stem <- file.path(out,"private",paste(job$analysis,job$kind,job$outcome,job$model,sep="_"))
    resume <- file.exists(paste0(stem,".csv"))
    if(job$kind=="cox") resume <- resume && file.exists(paste0(stem,"_PH.csv"))
    if(job$analysis=="strict40" && job$model!="Model1") resume <- resume && file.exists(paste0(stem,"_D1.csv"))
    if(resume) return(fread(paste0(stem,".csv")))
    fit_one(job)
  }
  records <- parallel::mclapply(seq_len(nrow(model_grid)),register,mc.cores=4L,mc.set.seed=FALSE,mc.preschedule=FALSE)
  failed <- which(!vapply(records,is.data.table,logical(1)))
  if(length(failed)) { print(model_grid[failed]); print(records[failed]); stop("Failed regression fits") }
  estimates <- rbindlist(records)
  class <- estimates[grepl("^trajectory_classC[12356]$",term)]
  class[,class:=sub("^trajectory_class","",term)]
  stopifnot(nrow(class)==nrow(model_grid)*5L,!anyDuplicated(class,by=c("analysis","outcome","kind","model","term")),
            all(class$conf_low>0 & class$conf_low<class$ratio & class$ratio<class$conf_high))
  fwrite(estimates,file.path(out,"results/sensitivity_all_terms.csv"))
  fwrite(class,file.path(out,"results/sensitivity_class_effects.csv"))
  for (pattern in c("_PH","_D1")) {
    matches <- list.files(file.path(out,"private"),paste0(pattern,"[.]csv$"),full.names=TRUE)
    if(length(matches)) fwrite(rbindlist(lapply(matches,fread)),file.path(out,"results",paste0("sensitivity",pattern,".csv")))
  }
  stamp("V15 sensitivity fits and diagnostics complete.")
})
