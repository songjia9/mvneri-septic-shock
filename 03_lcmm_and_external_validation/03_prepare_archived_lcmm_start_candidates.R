stopifnot(Sys.getenv("RSTUDIO")=="1")
suppressPackageStartupMessages({library(lcmm);library(data.table);library(digest)})
setDTthreads(1)
out <- "修改_1/R1-M2_MIMIC新版mVNERi_LCMM"
raw <- file.path("修改_1/R1-M2_mVNERi三库重算/private","MIMIC-IV_LCMM_input.csv")
old <- "数据和代码/septic_shock_mimiciv/lcmm_4871_ng2_7"
fitfile <- function(k) file.path(old,sprintf("ng%02d/model_ng%d_best.rds",k,k))
d <- fread(raw)
stopifnot(nrow(d)==54184L,uniqueN(d$id)==4871L,!anyDuplicated(d,by=c("id","t")),
 d[,all(between(t,1L,12L) & is.finite(value)&value>0&value<=400&abs(log10(value+.1)-y)<1e-9)],
 d[,all(n_on+n_off>=1 & n_on+n_off<=2)])
# Fit a centered/scaled polynomial for numerical conditioning; it spans the exact
# same fixed/mixture model as an uncentered quadratic in window number.
d[, z:=(t-6.5)/5.5]
d <- as.data.frame(d)
L <- function(...) {
 line <- paste(format(Sys.time(),"%T"),...)
 cat(line,"\n"); flush.console()
 cat(line,"\n",file=file.path(out,"进度.log"),append=TRUE)
}
atomic <- function(x,p) {saveRDS(x,paste0(p,".tmp"));stopifnot(file.rename(paste0(p,".tmp"),p))}
key <- list(input=digest(file=raw,algo="sha256"), version=as.character(packageVersion("lcmm")),coordinate="z=(t-6.5)/5.5",seal=2L)
mp <- file.path(out,"private/manifest.rds")
if(file.exists(mp))stopifnot(identical(readRDS(mp),key)) else atomic(key,mp)
writeLines(capture.output(sessionInfo()),file.path(out,"RStudio_sessionInfo.txt"))
m1path <- file.path(out,"private/initial.rds")
m1 <- if(file.exists(m1path)) readRDS(m1path) else hlme(y~z+I(z^2),random=~1,subject="id",data=d,maxiter=500)
stopifnot(m1$conv==1L)
if(!file.exists(m1path))atomic(m1,m1path)
L("Input verified / RStudio",Sys.getenv("RSTUDIO")," / N=4871, windows=54184; initialize")
freeze <- lapply(2:7,function(k) {
 o<-readRDS(fitfile(k)); b<-o$best
 c1<-tail(which(grepl("^intercept",names(b))),k)
 ix<-list(c1,which(grepl("^t($| class)",names(b))),which(grepl("^I\\(t\\^2\\)",names(b))))
 stopifnot(all(lengths(ix)==k))
 v<-o$pprob$class[match(d$id,o$pprob$stay_id)]
 stopifnot(!anyNA(v))
 for(j in seq_len(k)) {
   g<-coef(lm(y~z+I(z^2),data=d[v==j,]))
   for (a in seq_along(ix)) b[ix[[a]][j]]<-g[a]
 }
 b[(length(b)-1L):length(b)]<-tail(m1$best,2)
 list(b=b,ix=ix)
})
starts <- function(j,lo=1L,hi=20L) {
 tab <- CJ(k=j,s=lo:hi)
 lapply(seq_len(nrow(tab)),function(i) as.list(tab[i]))
}
DO <- function(job,phase) {
 k<-job$k; s<-job$s
 folder <- file.path(out,"private",sprintf("k%02d",k)); dir.create(folder,showWarnings=FALSE)
 file <- file.path(folder,sprintf("%s_%03d.rds",phase,s))
 if(file.exists(file)) return(readRDS(file)$rec)
 set.seed(20261122L+k*100000L+s)
 start <- proc.time()[["elapsed"]]
 warns <- character()
 args <- if(phase=="screen") {
   if(s>0L) quote(random(m1)) else {
    wb<-freeze[[k-1L]]
    b<-wb$b
    if(s<0) {
     b[seq_len(k-1L)]<-b[seq_len(k-1L)]+rnorm(k-1L,0,.35)
     for(i in seq_along(wb$ix)) b[wb$ix[[i]]]<-b[wb$ix[[i]]]+rnorm(k,0,c(.11,.13,.10)[i])
    }
    b
   }
 } else readRDS(file.path(folder,sprintf("screen_%03d.rds",s)))$fit$best
 limit <- if(phase=="screen") 12L else 500L
 z <- tryCatch(withCallingHandlers({
    if(is.language(args)) hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",ng=k,
          data=d,B=random(m1),maxiter=limit)
    else hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",ng=k,
          data=d,B=args,maxiter=limit)
 },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)e)
 bad <- inherits(z,"error")
 rec <- data.table(k,s,phase, random=s>0,conv=if(bad)NA_integer_ else z$conv,
      LL=if(bad)NA_real_ else z$loglik,it=if(bad)NA_integer_ else z$niter,
      sec=proc.time()[["elapsed"]]-start,error=if(bad)conditionMessage(z) else "",
      warning=paste(unique(warns),collapse=" | "))
 # Screening only needs the coefficient vector, never the individual posteriors.
 if(!bad && phase=="screen") z<-list(best=z$best)
 if(!bad && phase=="full" && !isTRUE(z$conv==1L)) z<-list(best=z$best)
 atomic(list(fit=z,rec=rec),file)
 L(phase,"K=",k,"start=",s,"conv=",rec$conv,"ll=",round(rec$LL,5),"sec=",round(rec$sec,2))
 rec
}
parallel_do <- function(jobs,phase,cores=8L) {
 result <- parallel::mclapply(jobs,DO,phase=phase,mc.cores=cores,mc.preschedule=TRUE,mc.set.seed=FALSE)
 stopifnot(!any(vapply(result,inherits,logical(1),"try-error")));rbindlist(result)
}
if(Sys.getenv("MVNERI_LCMM_CHECK_ONLY")=="1") quit(save="no")
# Interleaved starts; retain screen log-likelihoods then refine distinct seeds.
mk <- function(tab) lapply(seq_len(nrow(tab)),function(i) as.list(tab[i,.(k,s)]))
screen <- full <- data.table()
done <- integer()
for(group in 0:2) {
  pending <- setdiff(2:7,done)
  if(!length(pending)) break
  tab <- CJ(s=as.integer((20L*group+1):(20L*group+20L)),k=pending)
  if(group==0)tab<-rbind(CJ(s=-3:0,k=pending),tab)
  screen<-rbind(screen,parallel_do(mk(tab),"screen"))
  fwrite(screen,file.path(out,"初值筛选.csv"))
  repeat {
    met <- if(nrow(full)) full[conv==1L & is.finite(LL),.(best=max(LL),rep=sum(abs(LL-max(LL))<=.001)),by=k] else data.table(k=integer(),rep=integer())
    done <- met[rep>=2L,k]
    todo <- setdiff(pending,done)
    if(!length(todo))break
    bests <- screen[k %in% todo & is.finite(LL)][order(k,-LL)]
    if(nrow(full))bests<-bests[!full,on=.(k,s)]
    # Extend initial values if the current round did not confirm a maximum.
    chk <- bests[,head(.SD,if(group==0) 4L else 3L),by=k]
    if(nrow(full)){
       counts<-full[,.(nf=.N),by=k]
       chk<-counts[chk,on="k"][is.na(nf) | nf<if(group==0) 8L else if(group==1) 12L else 20L]
    }
    if(!nrow(chk))break
    full<-rbind(full,parallel_do(mk(chk),"full"))
    fwrite(full,file.path(out,"完整优化.csv"))

  }
}
L("Screen and refinement finished.")
source(file.path(out,"summarize.R"),local=environment(),encoding="UTF-8")
