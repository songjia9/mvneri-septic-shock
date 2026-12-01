suppressPackageStartupMessages({library(data.table);library(survival);library(mice)})
setDTthreads(2)
root <- "修改_1/B1-2_选择偏倚与中心聚类_20261128"
work <- function(p) file.path(root,"private",p)
pub <- function(x,p) fwrite(x,file.path(root,"results",paste0(p,".csv")),na="")
ref <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/private"
fig <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4"
old <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128/private"
pre <- function(db) readRDS(file.path(old,paste0("prepared_",db,".rds")))
source_ids <- function(db) fread(file.path(ref,paste0(db,"_cohort.csv")),select="id")$id
cl <- paste0("C",c(4,1,2,3,5,6))
time_numeric <- function(x) as.numeric(as.POSIXct(x,tz="UTC",format="%Y-%m-%d %H:%M:%OS"))
fit_effects <- function(fits, n, events, terms=grep("^trajectory_class",names(coef(fits[[1]])),value=TRUE),
                        covariances=lapply(fits,vcov),complete_df=NULL) {
  rbindlist(lapply(terms,function(term) {
    q <- vapply(fits,function(f) unname(coef(f)[term]),0.0)
    u <- vapply(covariances,function(v) unname(v[term,term]),0.0)
    stopifnot(all(is.finite(q)),all(is.finite(u)),all(u>0))
    k <- length(coef(fits[[1]]))
    p <- if(length(q)>1L) pool.scalar(q,u,n=if(is.null(complete_df)) n else complete_df+k,k=k) else
      list(qbar=q,t=u,df=if(is.null(complete_df)) Inf else complete_df)
    se <- sqrt(p$t)
    ci <- exp(p$qbar+c(-1,1)*qt(.975,p$df)*se)
    data.table(term=sub("trajectory_class","",term),n=n,events=events,ratio=exp(p$qbar),
               lo=ci[1],hi=ci[2],p=2*pt(-abs(p$qbar/se),p$df))
  }))
}
global_wald <- function(fits, terms, covariances=lapply(fits,vcov),complete_df=NULL) {
  Q <- do.call(rbind,lapply(fits,function(x) coef(x)[terms]))
  W <- Reduce("+",lapply(covariances,function(x) x[terms,terms,drop=FALSE]))/nrow(Q)
  q <- colMeans(Q)
  k <- length(q)
  if(nrow(Q)>1L) {
    B <- cov(Q)
    a <- getFromNamespace(".D1","mitml")(t(Q),simplify2array(lapply(covariances,function(x) x[terms,terms,drop=FALSE])),df.com=complete_df)
    return(data.table(test="Rubin D1", df=k, statistic=as.numeric(a$F), denominator_df=a$v,
                      p=pf(as.numeric(a$F),k,a$v,lower.tail=FALSE)))
  }
  w <- drop(crossprod(q,solve(W,q)))
  if(!is.null(complete_df)) return(data.table(test="Wald F",df=k,statistic=w/k,denominator_df=complete_df,p=pf(w/k,k,complete_df,lower.tail=FALSE)))
  data.table(test="Wald chi-square",df=k,statistic=w,denominator_df=NA_real_,p=pchisq(w,k,lower.tail=FALSE))
}
