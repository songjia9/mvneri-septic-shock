stopifnot(Sys.getenv("RSTUDIO")=="1")
suppressPackageStartupMessages({library(lcmm);library(data.table);library(digest)})
setDTthreads(1L)
out <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
previous <- "修改_1/R1-M2_MIMIC新版mVNERi_LCMM"
source_default <- "修改_1/R1-M2_mVNERi三库重算/private"
source_eicu <- "修改_1/R1-M2_eICU_120分钟前值延续/private"
pub <- function(x,name) fwrite(x,file.path(out,paste0(name,".csv")),bom=TRUE,na="")
priv <- function(name) file.path(out,"private",name)
atomic <- function(x,path) {
  saveRDS(x,paste0(path,".tmp"))
  stopifnot(file.rename(paste0(path,".tmp"),path))
}
L <- function(...) {
  s <- paste(format(Sys.time(),"%T"),...)
  cat(s,"\n"); flush.console()
  cat(s,"\n",file=file.path(out,"进度.log"),append=TRUE)
}
files <- data.table(database=c("MIMIC-IV","eICU","HiRID"),
                    folder=c(source_default,source_eicu,source_default),
                    v8_n=c(4871L,976L,1902L), n=c(4863L,609L,1877L),
                    windows=c(54132L,6024L,20711L))
screen_cohort <- function(database,folder,v8_n,n,windows) {
  e <- fread(file.path(folder,paste0(database,"_eligibility.csv")))
  x <- fread(file.path(folder,paste0(database,"_LCMM_input.csv")))
  stopifnot(nrow(e)==v8_n,!anyDuplicated(e$id),all(e$v8_drug_rule),all(e$v8_windows>=6),
            !anyDuplicated(x,by=c("id","t")),all(x$id %in% e$id),
            all(between(x$t,1L,12L)),all(x$value>0 & x$value<=400),
            all(abs(log10(x$value+.1)-x$y)<1e-10),all(between(x$n_on+x$n_off,1,2)))
  counts <- x[,.(on=sum(n_on>0),observed=.N),by=id]
  counts <- counts[e,on="id"]
  stopifnot(all(fcoalesce(counts$on,0L)==counts$n_on_windows),
            all(fcoalesce(counts$observed,0L)==counts$new_windows))
  keep <- counts[n_on_windows>=6]
  x <- x[keep[,.(id)],on="id",nomatch=0L]
  setorder(x,id,t)
  stopifnot(nrow(keep)==n,nrow(x)==windows,uniqueN(x$id)==n)
  fwrite(x,priv(paste0(database,"_LCMM_input.csv")))
  fwrite(keep[,.(id,v8_windows,v8_drug_rule,n_on_windows,new_windows,source)],
         priv(paste0(database,"_cohort.csv")))
  list(x=x,summary=x[,.(database=database,v8_n=v8_n,n=n,windows=.N,
             on_only=sum(n_on>0 & n_off==0),off_only=sum(n_on==0 & n_off>0),
             mixed=sum(n_on>0 & n_off>0),io_patients=uniqueN(id[source=="IO"]))])
}
cohorts <- setNames(lapply(seq_len(nrow(files)),function(j)
  do.call(screen_cohort,as.list(files[j]))),files$database)
pub(rbindlist(lapply(cohorts,`[[`,"summary")),"三库分析分母")
writeLines(capture.output(sessionInfo()),file.path(out,"RStudio_sessionInfo.txt"))
d <- as.data.frame(cohorts[["MIMIC-IV"]]$x[,.(id,y,z=(t-6.5)/5.5)])
manifest <- list(input=digest(d,algo="sha256"),lcmm=as.character(packageVersion("lcmm")),method="refit-v1")
if (file.exists(priv("manifest.rds"))) {
  stopifnot(identical(readRDS(priv("manifest.rds")),manifest))
} else {
  atomic(manifest,priv("manifest.rds"))
}
L("Cohort inputs verified, MIMIC N =", length(unique(d$id)))

# Reuse the previous broad search as a bank of initial coefficients. Re-rank
# those coefficients on this cohort and optimize all retained candidates here.
previous_screen <- fread(file.path(previous,"初值筛选.csv"))
previous_full <- fread(file.path(previous,"完整优化.csv"))
seed_vector <- function(k,s,phase) {
  fit <- readRDS(file.path(previous,"private",sprintf("k%02d",k),sprintf("%s_%03d.rds",phase,s)))
  fit$fit$best
}
model <- function(k,b,iterations) {
  hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
       data=d,ng=k,B=b,maxiter=iterations)
}
jobs <- rbindlist(lapply(2:7,function(g) {
  a <- previous_screen[k==g & random==TRUE & is.finite(LL),.(k,s,phase)]
  stopifnot(nrow(a)>=20)
  a
}))
score <- function(j) {
  k <- jobs$k[j]; s <- jobs$s[j]
  b <- seed_vector(k,s,"screen")
  f <- model(k,b,0)
  data.table(k=k,s=s,logLik=f$loglik)
}
cores <- min(8L,parallel::detectCores(logical=FALSE),na.rm=TRUE)
scores <- rbindlist(parallel::mclapply(seq_len(nrow(jobs)),score,mc.cores=cores))
stopifnot(all(is.finite(scores$logLik)))
pub(scores,"起始系数_在新队列的似然")
L("Old random-start candidates scored on new cohort:", nrow(scores))

start <- rbindlist(lapply(2:7,function(g) {
  # Retain multiple previous solutions, and independent random-start trajectories
  # selected on the new cohort. Keep a perturbed previous winner as a separate start.
  a <- previous_full[k==g & conv==1 & is.finite(LL)][order(-LL,s)]
  b <- scores[k==g][order(-logLik,s)]
  rbind(a[seq_len(min(.N,2L)),.(k,s,seed="full")],
        b[seq_len(min(.N,4L)),.(k,s,seed="screen")],
        a[1,.(k,s,seed="perturbed")])
}))
start[, run:=seq_len(.N),by=k]
fit_one <- function(j) {
  k <- start$k[j]; run <- start$run[j]; s <- start$s[j]; seed <- start$seed[j]
  path <- priv(sprintf("refit_K%d_%02d.rds",k,run))
  if (file.exists(path)) return(readRDS(path)$row)
  b <- seed_vector(k,s,if (seed=="perturbed") "full" else seed)
  if (seed=="perturbed") {
    set.seed(20261122L+k)
    coefficients <- seq_len(length(b)-2L)
    b[coefficients] <- b[coefficients]+rnorm(length(coefficients),0,.025)
  }
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(model(k,b,500L),warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),error=function(e)e)
  good <- inherits(fit,"hlme")
  row <- data.table(k=k,run=run,previous_seed=s,start_source=seed,
                      conv=if (good) fit$conv else NA_integer_,
                      logLik=if (good) fit$loglik else NA_real_,
                      iterations=if (good) fit$niter else NA_integer_,
                      warning=paste(unique(warnings),collapse=" | "),
                      error=if (good) "" else conditionMessage(fit))
  atomic(list(fit=if (good && fit$conv==1L) fit else NULL,row=row),path)
  L("Optimized K",k,"run",run,"conv",row$conv,"LL",round(row$logLik,5))
  row
}
fits <- rbindlist(parallel::mclapply(seq_len(nrow(start)),fit_one,mc.cores=cores,mc.preschedule=FALSE))
pub(fits,"新队列完整优化")
source(file.path(out,"summarize_transfer.R"),local=environment(),encoding="UTF-8")
