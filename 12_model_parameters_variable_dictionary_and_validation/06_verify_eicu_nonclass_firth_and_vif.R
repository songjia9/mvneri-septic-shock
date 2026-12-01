# Reproduce the 38 non-class S18 rows from the same eICU cohort, imputation
# seed, formulas and Firth fit used for V16 class coefficients.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages({library(data.table); library(mice)})
setDTthreads(2L)
work <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
code <- readLines(file.path(work,"scripts/Figure_4_models.R"), warn=FALSE)
use_block <- function(start,end) {
  i <- match(TRUE,startsWith(code,start))
  j <- match(TRUE,startsWith(code,end))
  stopifnot(is.finite(i),is.finite(j),i<j)
  eval(parse(text=code[i:(j-1L)]), envir=.GlobalEnv)
}
pub <- function(...) invisible(NULL)
read_private <- function(name) fread(file.path(work,"private/Figure_3_4",name),data.table=FALSE)
helpers <- readLines("修改_1/R1-M2_C4参照与构念核查/scripts/refit_firth_helpers.R")
# Import the fitting functions and packages for this independent command-line audit.
eval(parse(text=helpers[!startsWith(helpers,"stopifnot(Sys.getenv")]))
use_block("  levels4 <-", "  pool_one <-")
use_block("  covars <-", "  mr <-")
use_block("  er <-", "  hr <-")
stopifnot(nrow(er)==576L,sum(eh)==560L,sum(er$icu_death)==166L,sum(er$hospital_death[eh])==205L)
out <- rbindlist(lapply(c("ICU","Hospital"),function(endpoint) {
  hospital <- endpoint=="Hospital"
  y <- if(hospital) "hospital_death" else "icu_death"
  rbindlist(lapply(names(f_e),function(model) {
    d <- if(model=="Model1") list(er) else ei
    if(hospital) d <- lapply(d,function(x) x[eh,,drop=FALSE])
    n <- nrow(d[[1L]])
    fm <- as.formula(paste(y,"~",f_e[[model]]))
    models <- lapply(d,function(x) firth_fit(fm,x,profile=FALSE))
    terms <- names(coef(models[[1L]]))
    rbindlist(lapply(terms[!startsWith(terms,"trajectory_class")],function(term) {
      b <- vapply(models,function(f) unname(coef(f)[term]),0)
      v <- vapply(models,function(f) unname(vcov(f)[term,term]),0)
      pool <- if(length(models)>1L) mice::pool.scalar(b,v,n=n,k=length(terms)) else
        list(qbar=b[1L],t=v[1L],df=Inf)
      z <- pool$qbar
      se <- sqrt(pool$t)
      ci <- exp(z+c(-1,1)*qt(.975,pool$df)*se)
      data.table(endpoint,model,term,n,events=sum(d[[1L]][[y]]),estimate=z,se=se,df=pool$df,
                 or=exp(z),lower=ci[1L],upper=ci[2L],p=2*pt(-abs(z/se),pool$df))
    }))
  }))
}))
stopifnot(nrow(out)==38L)
fwrite(out,args[1L])

vif_details <- rbindlist(lapply(c("ICU","Hospital"),function(endpoint) {
  rbindlist(lapply(names(f_e),function(model) {
    fm <- as.formula(paste("~", f_e[[model]]))
    rbindlist(lapply(seq_along(ei),function(index) {
      d <- if(endpoint=="ICU") ei[[index]] else ei[[index]][eh,,drop=FALSE]
      x <- model.matrix(fm,d)
      v <- diag(solve(cor(x[,-1L,drop=FALSE])))
      data.table(endpoint,model,term=attr(terms(fm),"term.labels")[attr(x,"assign")[-1L]],
                 coefficient=names(v),n=nrow(d),vif=unname(v))
    }))
  }))
}))
vif <- vif_details[,.(imputations=.N,min=min(vif),median=median(vif),max=max(vif)),
                   by=.(endpoint,model,term,coefficient,n)]
stopifnot(nrow(vif)==62L, all(vif$imputations==10L))
fwrite(vif,args[2L])
