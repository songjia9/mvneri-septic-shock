fit_capture <- function(expr) {
  w <- character()
  value <- withCallingHandlers(expr,warning=function(e) {
    w <<- c(w,conditionMessage(e));invokeRestart("muffleWarning")
  })
  list(value=value,warn=unique(w))
}
cf <- function(formula, dat, robust=FALSE, keep_model=TRUE) {
  v <- fit_capture({
    if(robust) survival::coxph(formula,data=dat,cluster=stay_id,robust=TRUE,ties="efron",
                         x=TRUE,y=keep_model,model=keep_model,control=coxph.control(iter.max=70))
    else survival::coxph(formula,data=dat,ties="efron",x=TRUE,y=keep_model,
                          model=keep_model,control=coxph.control(iter.max=70))
  })
  f <- v$value
  if (!all(is.finite(coef(f)))||any(diag(vcov(f))<=0)||
      any(grepl("converg|singular|infinite|ran out",v$warn,ignore.case=TRUE))) {
    stop("Unstable Cox fit: ",paste(deparse(formula),collapse=" ")," ",paste(v$warn,collapse=" | "))
  }
  if (length(v$warn)) cat(paste(v$warn,collapse=" | "),"\n",file="audit/cox_warnings.txt",append=TRUE)
  f
}
cfits <- function(formula,ds,robust=FALSE) lapply(ds,function(d)cf(formula,d,robust=robust))
joint <- function(fits,reduced,events) {
  r <- mitml::testModels(fits,reduced,method="D1",
                         df.com=events-length(coef(fits[[1L]])))$test
  data.table(F=unname(r[1,1]),df1=unname(r[1,2]),df2=unname(r[1,3]),p=unname(r[1,4]))
}
mat_fit <- function(fit,newdata) model.matrix(fit,newdata)[,names(coef(fit)),drop=FALSE]
contrast_rows <- function(fits,L,events) {
  L <- as.matrix(L)
  M <- length(fits)
  p <- ncol(L)
  Q <- vapply(fits,function(f) as.numeric(L%*%coef(f)),numeric(nrow(L)))
  U <- vapply(fits,function(f) rowSums((L%*%vcov(f))*L),numeric(nrow(L)))
  Q <- matrix(Q,nrow=nrow(L),ncol=M); U <- matrix(U,nrow=nrow(L),ncol=M)
  res <- lapply(seq_len(nrow(L)),function(i) {
    if (all(abs(L[i,])<1e-13)) return(c(logHR=0,SE=0,HR=1,lower=1,upper=1,p=1,df=Inf))
    o <- mice::pool.scalar(Q[i,],U[i,],n=events,k=p)
    stopifnot(is.finite(o$t),o$t>0,o$df>0)
    se <- sqrt(o$t)
    c(logHR=o$qbar,SE=se,HR=exp(o$qbar),
      lower=exp(o$qbar-qt(.975,o$df)*se),upper=exp(o$qbar+qt(.975,o$df)*se),
      p=2*pt(-abs(o$qbar/se),o$df),df=o$df)
  })
  as.data.table(do.call(rbind,res))
}
# D1 for arbitrary linear contrasts; equivalent to the nested-model D1 when L selects terms.
contrast_set <- function(fits,L,events) {
  if(nrow(L)==1L) return(contrast_rows(fits,L,events))
  Q <- vapply(fits,function(f) as.numeric(L%*%coef(f)),numeric(nrow(L)))
  U <- array(unlist(lapply(fits,function(f)L%*%vcov(f)%*%t(L))),
             c(nrow(L),nrow(L),length(fits)))
  a <- getFromNamespace(".D1","mitml")(Q,U,events-ncol(L))
  stopifnot(is.finite(a$F),is.finite(a$v),a$v>0)
  data.table(F=as.numeric(a$F), df1=a$k,df2=a$v,p=pf(a$F,a$k,a$v,lower.tail=FALSE))
}
pooled_coefs <- function(fits,events) {
  cn <- names(coef(fits[[1L]]))
  cbind(data.table(term=cn),contrast_rows(fits,diag(length(cn)),events))
}
diag_results <- function(fits) {
  rbindlist(lapply(seq_along(fits),function(i) {
    f <- fits[[i]]
    a <- tryCatch(survival::cox.zph(f,transform="km")$table,error=function(e)NULL)
    ph <- if(is.null(a)) data.table(type="PH",term="FAILED",p=NA_real_,value=NA_real_,df=NA_real_) else
      data.table(type="PH",term=rownames(a),p=a[,3],value=a[,1],df=a[,2])
    cc <- cor(f$x)
    gv <- tryCatch(diag(solve(cc)),error=function(e)rep(NA_real_,ncol(cc)))
    vi <- data.table(type="coefficient VIF",term=colnames(cc),p=NA_real_,value=gv,df=NA_real_)
    rbind(ph,vi)[,imputation:=i]
  }))
}
validate_imputed <- function(obs,comp) {
  for(k in c("sofa","log_lac")){
    co <- !is.na(obs[[k]])
    stopifnot(all(is.finite(comp[[k]])),all(comp[[k]][co]==obs[[k]][co]))
  }
  stopifnot(all(comp$sofa>=0 & comp$sofa<=24 & comp$sofa==floor(comp$sofa)),
            all(2^comp$log_lac>0),all(is.finite(2^comp$log_lac)))
  invisible(TRUE)
}
imputation_ranges <- function(raw,sets) rbindlist(lapply(c("sofa","log_lac"),function(k){
  miss <- is.na(raw[[k]])
  orig <- raw[[k]][!miss];imp <- unlist(lapply(sets,function(z) z[[k]][miss]))
  if(k=="log_lac"){orig <- 2^orig;imp <- 2^imp}
  if(k=="sofa") k <- "基线SOFA" else k <- "基线乳酸"
  a <- function(z) unname(quantile(z,c(.25,.5,.75),na.rm=TRUE))
  rbindlist(lapply(list(observed=orig,imputed=imp),function(x){
    q <- a(x)
    data.table(field=k,n_values=length(x),min=min(x),q1=q[1],median=q[2],q3=q[3],max=max(x))
  }),idcol="type")
}))
to_intervals <- function(ss,w) {
  ix <- match(ss$stay_id,w$stay_id)
  stopifnot(!anyNA(ix))
  z <- ss
  for(k in setdiff(names(w),c("stay_id","t","e"))) z[[k]] <- w[[k]][ix]
  z
}
hazard_design <- function(ss) {
  et <- sort(unique(ss$tstop[ss$e==1L]))
  risk <- outer(et,ss$tstart,`>`)&outer(et,ss$tstop,`<=`)
  deaths <- outer(et,ss$tstop,`==`)&matrix(ss$e==1L,nrow=length(et),ncol=nrow(ss),byrow=TRUE)
  list(risk=risk*1,deaths=deaths*1,d=rowSums(deaths),i0=findInterval(ss$tstart,et),i1=findInterval(ss$tstop,et))
}
hazard_steps <- function(d,eta) {
  shift <- max(eta);rr <- exp(eta-shift)
  r <- as.numeric(d$risk%*%rr);e <- as.numeric(d$deaths%*%rr)
  inc <- vapply(seq_along(r),function(j)
    sum(1/(r[j]-(seq_len(d$d[j])-1)/d$d[j]*e[j])),numeric(1))*exp(-shift)
  stopifnot(all(is.finite(inc)), all(inc>0))
  h <- c(0,cumsum(inc)); h[d$i1+1L]-h[d$i0+1L]
}
ord_probs <- function(w,X,miss,levels) {
  f <- w
  f$ord <- ordered(f$sofa,levels=levels)
  p <- MASS::polr(ord ~ age10 + gender + log_lac + charlson + rrt + g + Astart + late24_48 + switch_h,
                 data=f,Hess=TRUE,method="logistic")
  stopifnot(p$convergence==0L,identical(colnames(X),names(coef(p))))
  nb <- length(coef(p));cut <- p$zeta
  d <- MASS::mvrnorm(1L,c(coef(p),cut[1L],log(diff(cut))),MASS::ginv(p$Hessian))
  cuts <- cumsum(c(d[nb+1L],exp(d[-seq_len(nb+1L)])))
  eta <- as.numeric(X[miss,,drop=FALSE]%*%d[seq_len(nb)])
  a <- plogis(outer(eta,cuts,function(x,y)y-x))
  cbind(a,1)-cbind(0,a)
}
cond_risk <- function(h,eta,ix,events,beta,cur) {
  o <- as.numeric(rowsum(h*exp(eta-beta*cur[ix]),ix,reorder=TRUE))
  stopifnot(length(o)==length(events),all(o>=0),all(o[events==1L]>0))
  o
}
td_multi_impute <- function(w,ss,formula,m,numit,seed) {
  # FCS: proportional-odds SOFA, normal log2 lactate. Condition each proposal on
  # the subject's full start-stop Cox likelihood using Efron baseline increments.
  set.seed(seed)
  stopifnot(!is.unsorted(w$stay_id),!anyDuplicated(w$stay_id),sum(w$e)==sum(ss$e))
  ia <- match(ss$stay_id,w$stay_id)
  d <- hazard_design(ss)
  miss_s <- which(is.na(w$sofa));miss_l <- which(is.na(w$log_lac))
  lev <- sort(unique(na.omit(w$sofa)))
  res <- trace <- vector("list",m)
  for (j in seq_len(m)) {
    z <- w
    z$sofa[miss_s] <- sample(na.omit(w$sofa),length(miss_s),replace=TRUE)
    z$log_lac[miss_l] <- sample(na.omit(w$log_lac),length(miss_l),replace=TRUE)
    ti <- vector("list",numit)
    for (k in seq_len(numit)) {
      fit <- cf(formula,to_intervals(ss,z),keep_model=FALSE)
      b <- MASS::mvrnorm(1,coef(fit),vcov(fit));names(b) <- names(coef(fit))
      eta <- as.numeric(fit$x%*%b)
      h <- hazard_steps(d,eta)
      Xo <- model.matrix(~age10+gender+log_lac+charlson+rrt+g+Astart+late24_48+switch_h,z)[,-1,drop=FALSE]
      pr <- ord_probs(z,Xo,miss_s,lev)
      Ho <- cond_risk(h,eta,ia,z$e,b["sofa"],z$sofa)[miss_s]
      bl <- b["sofa"]*lev
      lw <- outer(z$e[miss_s],bl)-outer(Ho,exp(bl))+log(pr)
      stopifnot(all(rowSums(is.finite(lw))>0))
      pw <- exp(lw-apply(lw,1,max))
      o <- z$sofa
      z$sofa[miss_s] <- vapply(seq_along(miss_s),function(i) sample(lev,1L,prob=pw[i,]),numeric(1))
      eta <- eta+b["sofa"]*(z$sofa-o)[ia]

      X <- model.matrix(~age10+gender+sofa+charlson+rrt+g+Astart+late24_48+switch_h,z)
      reg <- lm.fit(X,z$log_lac);stopifnot(reg$rank==ncol(X),reg$df.residual>0)
      sig <- sqrt(sum(reg$residuals^2)/rchisq(1,reg$df.residual))
      a <- MASS::mvrnorm(1,reg$coefficients,chol2inv(chol(crossprod(X)))*sig^2)
      mu <- as.numeric(X[miss_l,,drop=FALSE]%*%a)
      bl <- b["log_lac"];Hl <- cond_risk(h,eta,ia,z$e,bl,z$log_lac)[miss_l]
      event <- z$e[miss_l]
      if(abs(bl)<1e-10) z$log_lac[miss_l] <- rnorm(length(miss_l),mu,sig) else {
        upper <- ifelse(event==1L,-log(pmax(Hl,.Machine$double.xmin))-1,0)
        todo <- seq_along(miss_l)
        for (trial in seq_len(10000L)) {
          if (!length(todo)) break
          v <- rnorm(length(todo),mu[todo],sig)
          ce <- bl*v
          ap <- event[todo]*ce-Hl[todo]*exp(ce)-upper[todo]
          stopifnot(all(ap<=1e-8))
          acc <- log(runif(length(todo)))<=ap
          z$log_lac[miss_l[todo[acc]]] <- v[acc]
          todo <- todo[!acc]
        }
        stopifnot(!length(todo))
      }
      ti[[k]] <- c(mean_sofa=mean(z$sofa[miss_s]),mean_log_lac=mean(z$log_lac[miss_l]),b)
    }
    validate_imputed(w,z)
    stopifnot(identical(w$stay_id,z$stay_id))
    res[[j]] <- z;trace[[j]] <- do.call(rbind,ti)
    if(j%%5L==0L) checkpoint(sprintf("Steroid imputation %s/%s",j,m))
  }
  list(complete=res,trace=trace,method="Substantive-model-compatible FCS at admission level; Efron interval-specific Cox likelihood",
       seed=seed,m=m,numit=numit)
}
