local({
  root <- "/path/to/VNERi"
  scratch <- "/tmp/vneri-two-sensitivity.n8hcV7"
  project <- file.path(root,"修改_1/R1-M2_三库统一有效在药窗_LCMM")
  old_sens <- file.path(root,"修改_1/R1-M2_新版十项敏感性分析/private")
  library(data.table)
  library(lcmm)
  setDTthreads(1L)
  note <- function(...) {
    msg <- paste(format(Sys.time(),"%T"), ...)
    cat(msg,"\n")
    cat(msg,"\n",file=file.path(scratch,"progress.log"),append=TRUE)
  }
  cc <- fread(file.path(project,"private/MIMIC-IV_cohort.csv"))
  h <- fread(file.path(root,"修改_1/R1-M2_mVNERi三库重算/private/MIMIC-IV_hourly.csv"))
  h <- h[id %in% cc$id]
  land <- fread(file.path(project,"V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"))
  flags <- fread(file.path(project,"V8对齐图表/更新附表S1-S3/private/dap_source_by_stay.csv"))[database=="mimic"]
  original <- fread(file.path(project,"private/MIMIC-IV_LCMM_input.csv"),select=c("id","t","value","y"))
  setorder(original,id,t)
  h[,t:=hour%/%2L+1L]
  stopifnot(nrow(cc)==4863L,nrow(land)==4540L,nrow(flags)==4863L,setequal(flags$id,cc$id),
            nrow(h)==24L*nrow(cc),!anyDuplicated(h,by=c("id","hour")),
            all(flags$arterial_hours+flags$cuff_hours > 0))
  good <- h[is.finite(mVNERi)]
  audit <- good[,.(n=.N),keyby=id][flags,on="id"]
  stopifnot(all(audit$n==audit$arterial_hours+audit$cuff_hours),
            all(is.finite(good$nee_eff) & good$nee_eff>=0 & good$hr_use>0 & good$dap_use>0),
            max(abs(good$mVNERi-good$dap_use/((good$nee_eff+0.01)*good$hr_use)))<1e-8)
  good[,c005:=dap_use/((nee_eff+0.005)*hr_use)]
  win <- good[,.(primary=median(mVNERi),candidate=median(c005),
                  on=any(nee_eff>0),off=any(nee_eff==0)),keyby=.(id,t)]
  stopifnot(nrow(win)==54132L,identical(win$id,original$id),identical(win$t,original$t),
            max(abs(win$primary-original$value))<1e-9,
            all(win$candidate>=win$primary),
            all(abs(good[nee_eff==0,c005/mVNERi]-2)<1e-10))
  art <- flags[dap_arterial_only==1L,id]
  stopifnot(length(art)==2538L, all(flags[id%in%art,cuff_hours]==0L))
  sets <- list(arterial=original[id %in% art],
               c005=win[,.(id,t,value=candidate,y=log10(candidate+0.1))])
  flow <- rbindlist(lapply(names(sets),function(a) {
    d <- sets[[a]]
    stopifnot(all(d[,.N,by=id]$N>=6L), all(cc[id%in%d$id,n_on_windows]>=6L))
    data.table(analysis=a,source=nrow(cc),trajectory=uniqueN(d$id),
               windows=nrow(d),landmark=uniqueN(d[id%in%land$stay_id,id]))
  }))
  ratio <- function(r) {
    qs <- quantile(r,c(.25,.5,.75,.95))
    list(n=length(r),q25=qs[1L],median=qs[2L],q75=qs[3L],q95=qs[4L])
  }
  hourly_change <- good[,ratio(c005/mVNERi),by=.(on=nee_eff>0)]
  window_change <- win[,ratio(candidate/primary),by=.(on,off)]
  saveRDS(list(flow=flow,sets=sets,hourly_change=hourly_change,window_change=window_change),
          file.path(scratch,"inputs.rds"))
  note("Dataset verified:", paste(capture.output(print(flow)),collapse=" "))
  canon <- readRDS(file.path(project,"private/MIMIC-IV_selected_model.rds"))
  primary <- canon$fit$best
  variants <- lapply(c("kotani7","winsor99"),function(k) readRDS(file.path(old_sens,k,"model_selected.rds"))$best)
  stopifnot(length(primary)==25L,all(lengths(variants)==25L))
  tasks <- list()
  for (a in names(sets)) {
    b <- list(primary=primary,kotani=variants[[1L]],winsor=variants[[2L]])
    for (j in 1:3) {
      set.seed(20261127L + 100L*match(a,names(sets)) + j)
      bs <- primary
      k <- seq_len(23L)
      bs[k] <- bs[k]+rnorm(length(k),0,c(0.035,0.10,0.18)[j])
      b[[paste0("perturb_",j)]] <- bs
    }
    tasks <- c(tasks, lapply(names(b),function(k)list(a=a,name=k,start=b[[k]])))
  }
  data <- lapply(sets,function(d)as.data.frame(d[,.(id,y,z=(t-6.5)/5.5)]))
  run <- function(job) {
    d <- data[[job$a]]
    f <- tryCatch(hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
                       data=d,ng=6L,B=job$start,maxiter=500),error=identity)
    stat <- data.table(analysis=job$a,start=job$name,conv=if(inherits(f,"hlme"))f$conv else NA_integer_,
                       iterations=if(inherits(f,"hlme"))f$niter else NA_integer_,
                       logLik=if(inherits(f,"hlme"))f$loglik else NA_real_,
                       message=if(inherits(f,"hlme"))"" else conditionMessage(f))
    if(inherits(f,"hlme") && f$conv==1L) saveRDS(f,file.path(scratch,paste(job$a,job$name,"rds",sep=".")))
    note(job$a,job$name,"conv",stat$conv,"logLik",round(stat$logLik,5))
    stat
  }
  cores <- min(8L,parallel::detectCores(logical=FALSE),na.rm=TRUE)
  fits <- rbindlist(parallel::mclapply(tasks,run,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE))
  write.csv(fits,file.path(scratch,"fit_audit.csv"),row.names=FALSE)
  best <- lapply(names(sets),function(a){
    x <- fits[analysis==a & conv==1L & is.finite(logLik)][order(-logLik,start)]
    stopifnot(nrow(x)>0L)
    f <- readRDS(file.path(scratch,paste(a,x$start[1L],"rds",sep=".")))
    stopifnot(f$ns==flow[analysis==a,trajectory],f$ng==6L)
    list(fit=f,converged=nrow(x),replications=sum(x$logLik[1L]-x$logLik<=0.001),tally=x)
  })
  names(best) <- names(sets)
  saveRDS(best,file.path(scratch,"fits.rds"))
  note("Selected both models, replicated =",paste(vapply(best,`[[`,integer(1L),"replications"),collapse=", "))
})
