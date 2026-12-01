local({
  stopifnot(Sys.getenv("RSTUDIO")=="1")
  suppressPackageStartupMessages({library(data.table);library(lcmm);library(digest)})
  setDTthreads(1L)
  out <- "修改_1/R1-M2_新版十项敏感性分析"
  project <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  path <- function(...) file.path(out,"private",...)
  write_atomic <- function(x,p) {
    tmp <- paste0(p,".tmp")
    saveRDS(x,tmp)
    stopifnot(file.rename(tmp,p))
  }
  log <- function(...) {
    s <- paste(format(Sys.time(),"%T"),...)
    cat(s,"\n");flush.console()
    cat(s,"\n",file=file.path(out,"audit/fit_progress.log"),append=TRUE)
  }
  flow <- fread(file.path(out,"results/analysis_populations_refits.csv"))
  base <- readRDS(file.path(project,"private/MIMIC-IV_selected_model.rds"))
  ids <- flow$analysis
  data <- setNames(lapply(ids,function(a){
    x <- fread(path(paste0(a,"_long.csv")))
    as.data.frame(x[,.(id,y,z=(t-6.5)/5.5)])
  }),ids)
  cores <- min(8L,parallel::detectCores(logical=FALSE),na.rm=TRUE)
  cv <- function(k) max(1L,min(cores,k))
  seed <- function(i,j) 20261124L+1000L*i+j
  specs <- lapply(ids,function(a) {
    d <- data[[a]]
    m <- file.path(path(a),"manifest.rds")
    dir.create(dirname(m),showWarnings=FALSE,mode="0700")
    now <- list(data=digest(d,algo="sha256"),template=base$fit$best,version=as.character(packageVersion("lcmm")),
                fixed="quadratic centered; random intercept",screening=20L,maximum=500L)
    if(file.exists(m)) stopifnot(identical(now,readRDS(m))) else write_atomic(now,m)
    m1f <- path(a,"single.rds")
    if(file.exists(m1f)) return(readRDS(m1f))
    z <- hlme(y~z+I(z^2),random=~1,subject="id",data=d,ng=1,maxiter=500)
    stopifnot(z$conv==1L)
    write_atomic(z,m1f)
    z
  })
  run_one <- function(i,j,phase,coef_start=NULL) {
    a <- ids[i]
    dest <- path(a,sprintf("%s_%02d.rds",phase,j))
    if(file.exists(dest)){
      saved <- readRDS(dest)$audit
      if(is.finite(saved$logLik)) return(saved)
    }
    set.seed(seed(i,j))
    dat <- data[[a]]
    m1 <- specs[[i]]
    f <- tryCatch({
      if(phase=="screen"){
        # lcmm resolves the model inside random() in its own namespace.
        call <- substitute(hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
                                data=dat,ng=6,B=random(MODEL),maxiter=12),list(MODEL=m1))
        eval(call)
      } else {
        hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",data=dat,ng=6,
             B=coef_start,maxiter=500)
      }
    },error=identity)
    if(inherits(f,"hlme")){
      row <- data.table(analysis=a,start=j,phase=phase,conv=f$conv,logLik=f$loglik,iterations=f$niter,error="")
      object <- if(phase=="screen") f$best else f
    } else {
      row <- data.table(analysis=a,start=j,phase=phase,conv=NA_integer_,logLik=NA_real_,
                        iterations=NA_integer_,error=conditionMessage(f))
      object <- NULL
    }
    write_atomic(list(audit=row,object=object),dest)
    if(phase=="full" || j%%5L==0L) log(a,phase,j,"conv",row$conv,"LL",round(row$logLik,5))
    row
  }
  dispatch <- function(jobs,fun){
    ans <- parallel::mclapply(seq_len(nrow(jobs)),function(k) fun(jobs[k]),mc.cores=cv(nrow(jobs)),
                              mc.preschedule=FALSE,mc.set.seed=FALSE)
    stopifnot(all(vapply(ans,is.data.table,logical(1))))
    rbindlist(ans)
  }
  log("RStudio: eight sensitivity refits; 20 randomized starts per dataset screened.")
  jobs <- CJ(j=1:20,i=seq_along(ids))
  scans <- dispatch(jobs,function(x) run_one(x$i,x$j,"screen"))
  ranked <- lapply(ids,function(a){
    s <- scans[analysis==a & is.finite(logLik)][order(-logLik,start)]
    stopifnot(nrow(s)>=6L)
    s$start
  })
  candidate <- function(i,j,ranks) {
    if(j==0L) return(base$fit$best)
    if(j==21L){
      set.seed(seed(i,j))
      b <- base$fit$best
      k <- seq_len(length(b)-2L)
      b[k] <- b[k]+rnorm(length(k),0,.035)
      return(b)
    }
    readRDS(path(ids[i],sprintf("screen_%02d.rds",j)))$object
  }
  starts <- rbindlist(lapply(seq_along(ids),function(i) data.table(i=i,j=c(0L,21L,head(ranked[[i]],6L)))))
  full <- dispatch(starts,function(x) run_one(x$i,x$j,"full",candidate(x$i,x$j,ranked)))
  replicated <- function(a,rows) {
    z <- rows[analysis==a & conv==1 & is.finite(logLik)]
    nrow(z)>0L && sum(max(z$logLik)-z$logLik<=.001)>=2L
  }
  missing <- which(!vapply(ids,replicated,logical(1),rows=full))
  if(length(missing)){
    extra <- rbindlist(lapply(missing,function(i) data.table(i=i,j=tail(ranked[[i]],-6L))))
    full <- rbind(full,dispatch(extra,function(x) run_one(x$i,x$j,"full",candidate(x$i,x$j,ranked))))
  }
  fwrite(rbind(scans,full),file.path(out,"results/LCMM_multistart_audit.csv"))
  fits <- rbindlist(lapply(ids,function(a){
    r <- full[analysis==a & conv==1 & is.finite(logLik)][order(-logLik,start)]
    stopifnot(nrow(r)>0L)
    fit <- readRDS(path(a,sprintf("full_%02d.rds",r$start[1])))$object
    stopifnot(fit$ns==flow[analysis==a,trajectory],fit$ng==6L,fit$conv==1L)
    write_atomic(fit,path(a,"model_selected.rds"))
    data.table(analysis=a,n_screened=scans[analysis==a,.N],n_full=full[analysis==a,.N],
               converged=nrow(r),best_start=r$start[1],replications=sum(r$logLik[1]-r$logLik<=.001),
               logLik=fit$loglik,BIC=fit$BIC)
  }))
  fwrite(fits,file.path(out,"results/LCMM_fit_summary.csv"))
  writeLines(capture.output(sessionInfo()),file.path(out,"audit/RStudio_fit_session.txt"))
  log("FINISHED: eight six-class sensitivity fits saved. Audit includes replication counts.")
})
