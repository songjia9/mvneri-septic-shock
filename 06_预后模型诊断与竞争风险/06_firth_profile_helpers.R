# Common fitting and pooling; intended to be sourced into each local RStudio analysis.
stopifnot(Sys.getenv('RSTUDIO')=='1')
suppressPackageStartupMessages(library(logistf))
firth_fit <- function(fm,x,profile=TRUE) {
 stopifnot(all(complete.cases(x[,all.vars(fm),drop=FALSE])))
 ciidx <- grep('^trajectory_classC[12356]$',colnames(model.matrix(fm,x)))
 f <- withCallingHandlers(logistf::logistf(fm,data=x,firth=TRUE,pl=profile,
  plconf=if(profile)ciidx else NULL,
  control=logistf::logistf.control(maxit=1000),
  plcontrol=logistf::logistpl.control(maxit=1000)),warning=function(w)stop(conditionMessage(w)))
 stopifnot(all(is.finite(coef(f))),all(is.finite(vcov(f))),all(abs(f$conv)<1e-4))
 f$call$formula <- fm
 attr(f,'cluster_n') <- nrow(x)
 # CLIP needs the identical completed data used for each fit. This object is private.
 attr(f,'completed_data') <- x
 f
}
firth_profile_pool <- function(fits,rows,ratio='ratio',lo='conf_low',hi='conf_high') {
 if(!inherits(fits[[1]],'logistf'))return(rows)
 cterms <- names(coef(fits[[1]]))[grepl('^trajectory_classC[12356]$',names(coef(fits[[1]])))]
 stopifnot(length(cterms)>=1L)
 cat('CLIP pooled class intervals; n=',nobs(fits[[1]]),' parameters=',length(coef(fits[[1]])),'\n');flush.console()
 ds <- lapply(fits,function(f)attr(f,'completed_data'))
 cp <- withCallingHandlers(logistf::CLIP.confint(obj=fits,variable=cterms,data=ds,
  control=logistf::logistf.control(maxit=1000)),warning=function(w)stop(conditionMessage(w)))
 stopifnot(identical(as.character(cp$variable),cterms))
 rows <- as.data.frame(rows)
 rows$method <- 'Firth logistic'
 rows$ci_method <- 'Wald / Rubin pooling'
 for(j in seq_along(cterms)) {
  ii <- which(rows$term==cterms[j]);stopifnot(length(ii)==1L)
  rows$estimate[ii] <- cp$estimate[j];rows[[ratio]][ii] <- exp(cp$estimate[j])
  rows[[lo]][ii] <- exp(cp$ci[j,1]);rows[[hi]][ii] <- exp(cp$ci[j,2])
  rows$p_value[ii] <- cp$pvalue[j];rows$ci_method[ii] <- 'CLIP pooled penalized profiles'
 }
 stopifnot(all(is.finite(rows[[ratio]])),all(is.finite(rows[[lo]])),all(is.finite(rows[[hi]])),
           all(rows[[lo]]<rows[[ratio]]),all(rows[[ratio]]<rows[[hi]]))
 attr(rows,'CLIP') <- cp
 rows
}
