suppressPackageStartupMessages({
  library(data.table); library(survival); library(mice); library(logistf); library(pROC)
})
setDTthreads(2)
root <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128"
work <- function(n) file.path(root, "private", n)
pub <- function(x, n) fwrite(x, file.path(root, "results", paste0(n, ".csv")), na = "")
flag_names <- paste0("sofa_", c("resp","coag","liver","cns","renal"), "_missing")
nuisance <- c("lm_m","lm_nee","lm_off","lm_off_unknown","sofa_24max","sofa_24end","lm_lac")
branches <- list(Base=character(), T12_mVNERi="lm_m",
  T12_and_drug=c("lm_m","lm_nee","lm_off","lm_off_unknown"),
  Full_max=c("lm_m","lm_nee","lm_off","lm_off_unknown","sofa_24max","lm_lac"),
  Full_endpoint=c("lm_m","lm_nee","lm_off","lm_off_unknown","sofa_24end","lm_lac"))
requested <- getOption("b11.cohort", commandArgs(trailingOnly=TRUE))
if (!length(requested)) requested <- c("MIMIC","eICU","HiRID")
info <- setNames(lapply(requested,function(db) readRDS(work(paste0("prepared_",db,".rds")))),requested)
foldpath <- "修改_1/R1-M2_返修预后与增量验证/private"
lookup <- fread(file.path(foldpath,"all_patient_folds.csv"), select=c("id","subject_id","fold"))
foldmodels <- lapply(1:5, function(k) readRDS(file.path(foldpath,sprintf("LCMM_fold_%d.rds",k))))
class_names <- c("C4","C1","C2","C3","C5","C6")
pool <- function(fits, term, label, n, difference=NULL) {
  ok <- vapply(fits, function(f) {
    ks <- c(term,difference)
    all(ks %in% names(coef(f))) && all(is.finite(coef(f)[ks])) &&
      all(is.finite(vcov(f)[ks,ks,drop=FALSE]))
  }, TRUE)
  if (!all(ok)) return(data.table(term=label, n=n, ratio=NA_real_, ci_low=NA_real_, ci_high=NA_real_,
        p=NA_real_, status="Not estimable in all imputations"))
  q <- vapply(fits, function(f) unname(coef(f)[term] - if (is.null(difference)) 0 else coef(f)[difference]), 0.0)
  v <- vapply(fits, function(f) {
    v <- vcov(f)
    v[term,term]+if (is.null(difference)) 0 else v[difference,difference]-2*v[term,difference]
  }, 0.0)
  if (any(!is.finite(v) | v <= 0)) return(data.table(term=label, n=n, ratio=NA_real_, ci_low=NA_real_,
        ci_high=NA_real_, p=NA_real_, status="Nonpositive contrast variance"))
  ans <- pool.scalar(q,v,n=n,k=length(coef(fits[[1]])))
  se <- sqrt(ans$t)
  ci <- ans$qbar + c(-1,1)*qt(.975,ans$df)*se
  data.table(term=label,n=n,ratio=exp(ans$qbar),ci_low=exp(ci[1]),ci_high=exp(ci[2]),
             p=2*pt(-abs(ans$qbar/se),ans$df),status="Estimable")
}
analysis_fx <- function(fits,n,events) {
  terms <- grep("^trajectory_classC",names(coef(fits[[1]])),value=TRUE)
  a <- rbindlist(lapply(terms,function(k) pool(fits,k,sub("trajectory_class","",k),n)))
  contrast <- pool(fits,"trajectory_classC2","C2 vs C3",n,"trajectory_classC3")
  rbind(a,contrast)[,events:=events]
}
endpoint <- function(d, ep, kind, db) {
  if (ep=="ICU") return(d)
  if (db=="eICU" || kind=="Cox") d[hosp_time_valid == 1L] else d[!is.na(hosp_death)]
}
outcome_vars <- list(ICU=c("icu_death","icu_time_days"), Hospital=c("hosp_death","hosp_time_days"))
impute_additions <- function(baseline, extra, covars, db) {
  lapply(seq_along(baseline), function(k) {
    d <- extra[baseline[[k]],on="id"]
    use <- c("trajectory_class", covars, "icu_death", nuisance)
    if (db != "HiRID") {
      d[, `:=`(icu_log_time=log1p(icu_time_days), hosp_log_time=log1p(fifelse(is.na(hosp_time_days) |
              hosp_time_days < 0,0,hosp_time_days)), hosp_aux=fifelse(is.na(hosp_death),0L,as.integer(hosp_death)),
              hosp_known=as.integer(!is.na(hosp_death)))]
      use <- c(use, "icu_log_time", "hosp_log_time", "hosp_aux","hosp_known")
    }
    input <- data.frame(d[,..use])
    targets <- intersect(nuisance, names(which(colSums(is.na(input))>0L)))
    if (length(targets)) {
      p <- make.predictorMatrix(input); p[!rownames(p) %in% targets,] <- 0L
      methods <- setNames(ifelse(names(input) %in% targets,"pmm",""), names(input))
      a <- mice(input,m=1,maxit=8,method=methods,predictorMatrix=p,seed=62700L+k,printFlag=FALSE)
      d[, (targets):=as.list(complete(a,1L)[targets])]
    }
    stopifnot(all(complete.cases(d[,c(covars,nuisance),with=FALSE])))
    d
  })
}
likelihood_test <- function(full, reduced) {
  ll <- function(f) as.numeric(logLik(f))
  k <- as.integer(attr(logLik(full[[1L]]),"df")-attr(logLik(reduced[[1L]]),"df"))
  chis <- 2 * (vapply(full,ll,0.0)-vapply(reduced,ll,0.0))
  if (k != 5L || any(!is.finite(chis) | chis < -1e-6)) return(data.table(k=k,p_lrt=NA_real_))
  chis <- pmax(chis,0)
  if (length(chis)==1L) return(data.table(k=k,p_lrt=pchisq(chis,k,lower.tail=FALSE)))
  z <- getFromNamespace(".D2","mitml")(d=chis,k=k)
  data.table(k=k,p_lrt=pf(max(0,z$F),k,z$v,lower.tail=FALSE),LRT_D2_F=z$F,LRT_D2_df2=z$v,
             LR_min=min(chis),LR_max=max(chis))
}
cox_warnings <- character()
fit <- function(d, fm, kind) {
  stopifnot(all(complete.cases(d[,all.vars(fm),with=FALSE])))
  if (kind=="Firth") return(logistf(fm, data=d, pl=FALSE, control=logistf.control(maxit=1000)))
  withCallingHandlers(if (kind=="Cox") coxph(fm, data=d, ties="efron", x=TRUE, y=TRUE) else
    glm(fm, data=d, family=binomial(), control=glm.control(maxit=70)),
    warning=function(w) {
      msg <- conditionMessage(w)
      if (kind=="Cox" && grepl("before variable",msg)) {
        indices <- as.integer(strsplit(gsub("[^0-9]+"," ",msg)," +")[[1L]])
        indices <- indices[!is.na(indices)]
        terms <- colnames(model.matrix(delete.response(terms(fm)),d))[-1L]
        msg <- paste0(msg," Terms: ",paste(terms[indices],collapse=", "))
      }
      cox_warnings <<- unique(c(cox_warnings,paste(kind,msg)))
      invokeRestart("muffleWarning")
    })
}
association <- function(db, item) {
  out <- list(); tests <- list()
  endpoints <- if (db=="HiRID") "ICU" else c("ICU","Hospital")
  added <- impute_additions(item$baseline, item$new, item$covars,db)
  for (ep in endpoints) for (kind in if (db=="HiRID") "Logistic" else c("Firth","Cox")) {
    vars <- outcome_vars[[ep]]
    y <- vars[1]
    lhs <- if (kind=="Cox") sprintf("Surv(%s,%s)",vars[2],y) else y
    for (step in names(branches)) {
      cv <- c(item$covars, branches[[step]])
      if (db=="HiRID") cv <- setdiff(cv,"lm_off_unknown")
      form <- reformulate(c("trajectory_class",cv),response=lhs)
      red <- reformulate(cv,response=lhs)
      base <- if (step=="Base") item$baseline else added
      ds <- lapply(base,endpoint,ep=ep,kind=kind,db=db)
      n <- nrow(ds[[1L]]); e <- sum(ds[[1L]][[y]])
      fs <- lapply(ds,fit,fm=form,kind=kind)
      eff <- analysis_fx(fs,n,e)
      out[[length(out)+1L]] <- eff[, `:=`(database=db,endpoint=ep,step=step,method=kind)]
      lik_kind <- if (kind=="Firth") "Logistic" else kind
      fs_lik <- if (lik_kind==kind) fs else lapply(ds,fit,fm=form,kind=lik_kind)
      rs <- lapply(ds,fit,fm=red,kind=lik_kind)
      tt <- likelihood_test(fs_lik,rs)
      tests[[length(tests)+1L]] <- tt[, `:=`(database=db,endpoint=ep,step=step,method=lik_kind,n=n,events=e)]
      cat(db,ep,kind,step,"n",n,"events",e,"\n"); flush.console()
    }
  }
  pub(rbindlist(out),paste0(db,"_adjusted_effects"))
  pub(rbindlist(tests,fill=TRUE),paste0(db,"_LRT_D2"))
  if(db=="MIMIC") {
    org <- item$raw[,c("id",flag_names),with=FALSE]
    pub(data.table(component=flag_names,n=nrow(org),missing=colSums(org[,..flag_names])),
      "MIMIC_baseline_SOFA_missing")
    sens <- list()
    for (model in c("Model2","Model3")) for(ep in endpoints) for (kind in c("Firth","Cox")) {
      y <- outcome_vars[[ep]][1]
      lhs <- if(kind=="Cox") sprintf("Surv(%s,%s)",outcome_vars[[ep]][2],y) else y
      b <- if(model=="Model2") setdiff(item$covars,c("charlson","fluid_l")) else item$covars
      ds <- lapply(item$baseline,endpoint,ep=ep,kind=kind,db=db)
      for (ff in c("Original","Five_missing_indicators")) {
        f <- reformulate(c("trajectory_class",b,if (ff!="Original") flag_names),lhs)
        fs <- lapply(ds,fit,fm=f,kind=kind)
        sens[[length(sens)+1L]] <- analysis_fx(fs,nrow(ds[[1L]]),sum(ds[[1L]][[y]]))[
             ,`:=`(model=model,endpoint=ep,method=kind,variant=ff)]
      }
    }
    pub(rbindlist(sens),"MIMIC_baseline_SOFA_sensitivity")
  }
}
fill_for_prediction <- function(tr, va, cv) {
  for (v in cv) {
    if (is.factor(tr[[v]])) {
      observed <- intersect(levels(tr[[v]]),unique(as.character(tr[[v]])))
      default <- observed[which.max(tabulate(match(tr[[v]],observed),length(observed)))]
      for (d in list(tr,va)) {
        value <- as.character(d[[v]])
        value[!value %in% observed] <- default
        set(d,j=v,value=factor(value,levels=observed))
      }
    } else {
      default <- median(tr[[v]],na.rm=TRUE)
      stopifnot(is.finite(default))
      set(tr,j=v,value=replace(tr[[v]],!is.finite(tr[[v]]),default))
      set(va,j=v,value=replace(va[[v]],!is.finite(va[[v]]),default))
    }
  }
}
brier_ipcw <- function(train_time, train_event, time, event, risk, horizon) {
  sf <- survfit(Surv(train_time,1L-train_event)~1)
  G <- function(x,left=FALSE) {
    z <- findInterval(x,sf$time,left.open=left)
    c(1,sf$surv)[z+1L]
  }
  b <- rep(0,length(event))
  first <- which(event==1L & time<=horizon)
  last <- which(time>horizon)
  if ((length(first) && any(G(time[first],TRUE)<=0)) || (length(last) && G(horizon)<=0))
    return(rep(NA_real_,length(event)))
  b[first] <- (1-risk[first])^2/G(time[first],TRUE)
  b[last] <- risk[last]^2/G(horizon)
  b
}
predict_fold <- function(tr,va,form,kind,y,tm,horizon) {
  # Fit on the fold-specific estimable design. Identical missingness indicators
  # (such as missing T12 mVNERi and NEE) contribute one column.
  rhs <- delete.response(terms(form))
  a <- model.matrix(rhs,tr)
  v <- model.matrix(rhs,va)
  q <- qr(a)
  keep <- sort(q$pivot[seq_len(q$rank)])
  keep <- setdiff(keep,match("(Intercept)",colnames(a)))
  if(length(keep)) {
    nms <- paste0("design",seq_along(keep))
    for(i in seq_along(keep)) {
      set(tr,j=nms[i],value=a[,keep[i]])
      set(va,j=nms[i],value=v[,keep[i]])
    }
  } else nms <- character()
  form <- reformulate(nms,deparse1(form[[2L]]))
  fitted <- fit(tr,form,kind)
  if(kind!="Cox") {
    pred <- if (kind=="Firth") predict(fitted, newdata=va,type="response") else
      predict(fitted, newdata=va,type="response")
    return(data.table(id=va$id,y=va[[y]],pred=as.numeric(pred),loss=(va[[y]]-pred)^2))
  }
  lp <- as.numeric(predict(fitted,newdata=va,type="lp",reference="sample"))
  bh <- basehaz(fitted,centered=TRUE)
  rate <- tail(c(0,bh$hazard[bh$time<=horizon]),1)
  risk <- -expm1(-rate*exp(lp))
  pred <- data.table(id=va$id,y=va[[y]],time=va[[tm]],pred=risk,lp=lp,
      loss=brier_ipcw(tr[[tm]],tr[[y]],va[[tm]],va[[y]],risk,horizon))
  pred
}
oof <- function(db,item) {
  d <- copy(item$raw)
  if(db=="MIMIC") d[lookup,on="id",fold:=i.fold] else {
    setorder(d,id)
    set.seed(63271L)
    d[,fold:=sample(rep(1:5,length.out=.N)),by=icu_death]
  }
  stopifnot(!anyNA(d$fold))
  pred <- list()
  for (ep in if (db=="HiRID") "ICU" else names(outcome_vars)) {
    y <- outcome_vars[[ep]][1]; tm <- outcome_vars[[ep]][2]; horizon <- if(ep=="ICU") 14 else 30
    for (kind in if(db=="HiRID") "Logistic" else c("Firth","Cox")) {
      z <- endpoint(d,ep,kind,db)
      for(k in 1:5) {
        tr <- z[fold!=k]; va <- z[fold==k]
        if(db=="MIMIC") {
          a <- as.data.table(foldmodels[[k]]$train); b <- as.data.table(foldmodels[[k]]$validation)
          stopifnot(all(tr$id %in% a$id),all(va$id %in% b$id),!length(intersect(a$id,b$id)))
          tr[,trajectory_class:=factor(a$class[match(id,a$id)],levels=1:6)]
          va[,trajectory_class:=factor(b$class[match(id,b$id)],levels=1:6)]
        }
        cvall <- c(item$covars,nuisance)
        extra <- cvall[vapply(cvall,function(v) {
          if (is.factor(tr[[v]]) || !anyNA(tr[[v]])) return(FALSE)
          miss <- is.na(tr[[v]])
          sum(miss) >= 10L && any(tr[[y]][miss] == 1L) && any(tr[[y]][miss] == 0L)
        },TRUE)]
        for(v in extra) {
          key <- paste0(v,"_missing")
          tr[,(key):=as.integer(is.na(get(v)))]
          va[,(key):=as.integer(is.na(get(v)))]
        }
        fill_for_prediction(tr,va,cvall)
        for(step in names(branches)) for(labeled in c(FALSE,TRUE)) {
          cv <- c(item$covars,branches[[step]])
          if (db=="HiRID") cv <- setdiff(cv,"lm_off_unknown")
          use <- c(cv,paste0(intersect(extra,cv),"_missing")[seq_along(intersect(extra,cv))])
          lhs <- if(kind=="Cox") sprintf("Surv(%s,%s)",tm,y) else y
          f <- reformulate(c(if(labeled) "trajectory_class",use),lhs)
          p <- predict_fold(tr,va,f,kind,y,tm,horizon)
          pred[[length(pred)+1L]] <- p[,`:=`(database=db,endpoint=ep,method=kind,fold=k,
                              step=step,has_class=labeled,n_train=nrow(tr))]
        }
      }
    }
  }
  a <- rbindlist(pred,fill=TRUE)
  stats <- a[, {
    if(method[1]=="Cox") {
      cr <- concordance(Surv(time,y)~lp,reverse=TRUE)$count
      .(n=.N,events=sum(y),discr_num=unname(cr[1]+.5*cr[3]),
            discr_den=unname(sum(cr[1:3])),brier_sum=sum(loss))
    } else {
      ad <- as.numeric(auc(y,pred,direction="<",quiet=TRUE))
      pairs <- sum(y)*(length(y)-sum(y))
      .(n=.N,events=sum(y),discr_num=ad*pairs,discr_den=as.numeric(pairs),brier_sum=sum(loss))
    }
  },by=.(database,endpoint,method,step,has_class,fold)]
  total <- stats[,.(n=sum(n),events=sum(events),discrimination=sum(discr_num)/sum(discr_den),
        brier=sum(brier_sum)/sum(n)),by=.(database,endpoint,method,step,has_class)]
  total[,metric:=ifelse(method=="Cox","Harrell C","AUROC")]
  pub(total,paste0(db,"_OOF_metrics"))
  key <- c("database","endpoint","method","step","metric","n","events")
  comp <- merge(total[has_class==TRUE],total[has_class==FALSE],by=key,suffixes=c("_with","_without"))
  comp[, `:=`(delta_discrimination=discrimination_with-discrimination_without,
              delta_brier=brier_with-brier_without)]
  pub(comp[,-c("has_class_with","has_class_without")],paste0(db,"_OOF_increment"))
  pub(stats,paste0(db,"_OOF_fold_metrics"))
}
if (!isTRUE(getOption("b11.functions_only"))) for(db in names(info)) {
  if (!isTRUE(getOption("b11.only_oof"))) association(db,info[[db]])
  oof(db,info[[db]])
  writeLines(cox_warnings,work(paste0(db,"_warnings.txt")))
}
