# Patient-level substantive-model-compatible chained equations for a fixed
# exposure Cox model: same ordinal SOFA and normal log-lactate proposal families.
cumulative_design <- function(time,event) {
  ix <- order(time);et <- sort(unique(time[event==1L]))
  at <- match(et,time[ix]);di <- tabulate(match(time[event==1L],et),length(et))
  list(ix=ix,di=di,at=at,hit=which(event==1L),gi=match(time[event==1L],et),
       uidx=findInterval(time,et))
}
cumulative_efron <- function(des,eta) {
  sh <- max(eta); rr <- exp(eta-sh)
  r <- rev(cumsum(rev(rr[des$ix])))[des$at]
  d <- as.numeric(rowsum(rr[des$hit],des$gi,reorder=TRUE))
  jumps <- vapply(seq_along(r),function(j)
    sum(1/(r[j]-(seq_len(des$di[j])-1)/des$di[j]*d[j])),numeric(1))*exp(-sh)
  stopifnot(all(is.finite(jumps)), all(jumps>0))
  c(0,cumsum(jumps))[des$uidx+1L]
}
ordinal_draw_absolute <- function(w,X,miss,lev,ordinal_formula) {
  w$ord <- ordered(w$sofa,levels=lev)
  p <- MASS::polr(ordinal_formula,
                 data=w,Hess=TRUE,method="logistic")
  stopifnot(p$convergence==0L,identical(names(coef(p)),colnames(X)))
  nb <- length(coef(p)); cut <- p$zeta
  draw <- MASS::mvrnorm(1,c(coef(p),cut[1L],log(diff(cut))),MASS::ginv(p$Hessian))
  cuts <- cumsum(c(draw[nb+1L],exp(draw[-seq_len(nb+1L)])))
  pp <- plogis(outer(as.numeric(X[miss,,drop=FALSE]%*%draw[seq_len(nb)]),
                    cuts,function(x,y)y-x))
  cbind(pp,1)-cbind(0,pp)
}
fit_precise <- function(f,z) {
  v <- fit_capture(coxph(f,data=z,ties="efron",x=TRUE,y=TRUE,
                         control=coxph.control(eps=1e-11,toler.inf=3e-5,iter.max=100)))
  a <- v$value
  if (any(grepl("did not converge|infinite|singular|ran out",v$warn,ignore.case=TRUE)))
    stop("SMC Cox fit did not pass convergence check: ",paste(v$warn,collapse=" | "))
  stopifnot(all(is.finite(coef(a))),all(is.finite(vcov(a))),all(diag(vcov(a))>0))
  a
}
impute_absolute <- function(w,formula,m=20L,numit=10L,seed=621301L,exposure_terms=c("xlin","xnl")) {
  set.seed(seed)
  prior_common <- c("age10","gender","charlson","rrt","g",exposure_terms)
  ordinal_formula <- reformulate(c(prior_common,"log_lac"),response="ord")
  ordinal_matrix <- reformulate(c(prior_common,"log_lac"))
  lactate_matrix <- reformulate(c(prior_common,"sofa"))
  des <- cumulative_design(w$t,w$e)
  ms <- which(is.na(w$sofa));ml <- which(is.na(w$log_lac))
  lev <- sort(unique(na.omit(w$sofa)))
  r <- ts <- vector("list",m)
  for (j in seq_len(m)) {
    w0 <- w
    w0$sofa[ms] <- sample(na.omit(w$sofa),size=length(ms),replace=TRUE)
    w0$log_lac[ml] <- sample(na.omit(w$log_lac),size=length(ml),replace=TRUE)
    tr <- vector("list",numit)
    for (k in seq_len(numit)) {
      fit <- fit_precise(formula,w0)
      if(j==1L && k==1L){
        compare <- basehaz(fit,centered=FALSE)
        od <- cumulative_efron(des,as.numeric(fit$x%*%coef(fit)))
        reference <- c(0,compare$hazard)[findInterval(w$t,compare$time)+1L]
        stopifnot(max(abs(od-reference))<1e-7)
      }
      b <- MASS::mvrnorm(1,coef(fit),vcov(fit)); names(b) <- names(coef(fit))
      eta <- as.numeric(fit$x%*%b)
      H <- cumulative_efron(des,eta)
      V <- model.matrix(ordinal_matrix,w0)[,-1L,drop=FALSE]
      Q <- ordinal_draw_absolute(w0,V,ms,lev,ordinal_formula)
      u <- b["sofa"]*lev
      ho <- H[ms]*exp(eta[ms]-b["sofa"]*w0$sofa[ms])
      lw <- outer(w0$e[ms],u)-outer(ho,exp(u))+log(Q)
      stopifnot(all(rowSums(is.finite(lw))>0))
      W <- exp(lw-apply(lw,1,max))
      old <- w0$sofa
      w0$sofa[ms] <- vapply(seq_along(ms),function(i)sample(lev,1L,prob=W[i,]),numeric(1))
      eta <- eta+b["sofa"]*(w0$sofa-old)

      X <- model.matrix(lactate_matrix,w0)
      f <- lm.fit(X,w0$log_lac)
      stopifnot(f$rank==ncol(X),f$df.residual>0)
      sig <- sqrt(sum(f$residuals^2)/rchisq(1,f$df.residual))
      beta <- MASS::mvrnorm(1,f$coefficients,chol2inv(chol(crossprod(X)))*sig^2)
      mu <- as.numeric(X[ml,,drop=FALSE]%*%beta)
      bl <- b["log_lac"]
      q <- H[ml]*exp(eta[ml]-bl*w0$log_lac[ml])
      e <- w0$e[ml]
      stopifnot(all(q[e==1L]>0))
      if (abs(bl)<1e-10) w0$log_lac[ml] <- rnorm(length(ml),mu,sig) else {
        upper <- ifelse(e==1L,-log(pmax(q,.Machine$double.xmin))-1,0)
        todo <- seq_along(ml)
        for (trial in seq_len(10000L)) {
          if (!length(todo)) break
          v <- rnorm(length(todo),mu[todo],sig)
          ce <- bl*v
          ap <- e[todo]*ce-q[todo]*exp(ce)-upper[todo]
          stopifnot(all(ap<=1e-8))
          acc <- log(runif(length(todo)))<=ap
          w0$log_lac[ml[todo[acc]]] <- v[acc]
          todo <- todo[!acc]
        }
        stopifnot(!length(todo))
      }
      tr[[k]] <- c(mean_sofa=mean(w0$sofa[ms]),mean_log_lac=mean(w0$log_lac[ml]),b)
    }
    validate_imputed(w,w0)
    r[[j]] <- w0;ts[[j]] <- do.call(rbind,tr)
    if(j%%5L==0L) checkpoint(sprintf("Imputation (%s): %d/%d",paste(exposure_terms,collapse="+"),j,m))
  }
  list(impDatasets=r,smCoefIter=ts,method="Fixed-exposure Cox SMC-FCS with Efron likelihood; ordinal SOFA and log-normal lactate",
       m=m,numit=numit,seed=seed)
}
