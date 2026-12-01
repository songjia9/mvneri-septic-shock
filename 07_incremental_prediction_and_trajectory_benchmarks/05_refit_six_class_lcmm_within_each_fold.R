suppressPackageStartupMessages({library(data.table); library(lcmm)})
setDTthreads(1L)
root <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128"
w <- fread(file.path(root,"private/matched_trajectory_input.csv"))
w[,z:=(t-6.5)/5.5]
arch <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/private"
lab <- fread(file.path(arch,"MIMIC-IV_posterior.csv"),select=c("id","display"))
w[lab,on="id",primary_label:=as.integer(i.display)]
stopifnot(!anyNA(w$primary_label))
fields <- c("inverse_nee","map_nee")
max_iter <- 340L
fits <- function(field) {
  d <- w[is.finite(get(field)),.(id,y=log10(get(field)+.1),z,primary_label)]
  # Patient summaries provide independent initial partitions in the early,
  # middle and late portions of the trajectory.
  s <- d[,.(y0=mean(y), dy=cov(z,y)/var(z),
          early=mean(y[z<(-.25)]), late=mean(y[z>.25])),by=id]
  for (v in setdiff(names(s),"id")) set(s,j=v,value=replace(s[[v]], !is.finite(s[[v]]),s$y0[!is.finite(s[[v]])]))
  x <- scale(s[,.(y0,dy,early,late)])
  vanilla <- hlme(y~z+I(z^2),random=~1,subject="id",data=d,ng=1,maxiter=250)
  init <- function(group) {
    d[, g := group]
    groups <- split(d, d$g)
    cc <- sapply(groups, function(a) coef(lm(y~z+I(z^2),data=a)))
    weights <- vapply(groups,function(a) uniqueN(a$id),integer(1))
    c(log(weights[1:5]/weights[6]), as.vector(t(cc)),tail(vanilla$best,2))
  }
  set.seed(6133L)
  z <- kmeans(x, centers=6L, nstart=20L)$cluster
  starts <- list(primary=init(d$primary_label),kmeans=init(z[match(d$id,s$id)]))
  ref <- starts$kmeans
  for (j in 1:2) {
    pert <- ref
    pert[1:23] <- pert[1:23] + rnorm(23L,0,c(.045,.12)[j])
    starts[[paste0("perturbed",j)]] <- pert
  }
  for (nm in names(starts)) {
    f <- try(hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
                  data=d,ng=6L,B=starts[[nm]],maxiter=max_iter),silent=TRUE)
    if (inherits(f,"hlme")) {
      valid <- f$conv==1L && is.finite(f$loglik) && all(tabulate(f$pprob$class,6L)>0L)
      cat(field,nm,f$conv,f$loglik,tabulate(f$pprob$class,6L),"\n")
      if(valid) saveRDS(f,file.path(root,"private",paste0(field,"_",nm,"_candidate.rds")))
    } else cat(field,nm,as.character(f),"\n")
    flush.console()
  }
}
parallel::mclapply(fields,fits,mc.cores=2L,mc.preschedule=FALSE)
