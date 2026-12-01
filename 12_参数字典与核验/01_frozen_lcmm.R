# Compute six-class mVNERi posterior probabilities from valid two-hour windows.
# The input may use any caller-supplied unique subject or admission identifier.
read_lcmm_parameters <- function(file, population=c("frozen","eicu","hirid")) {
  population <- match.arg(population)
  parameters <- read.csv(file)
  stopifnot(identical(parameters$position,seq_len(25L)))
  fit <- parameters[[population]]
  map <- parameters$published_class[6:11]
  stopifnot(length(fit)==25L,all(is.finite(fit)),setequal(map,1:6),all(fit[24:25]>0),
            identical(parameters$published_class[1:5],head(map,-1L)),
            identical(parameters$published_class[12:17],map),
            identical(parameters$published_class[18:23],map))
  list(coef=fit,map=map)
}

pair_hours_to_windows <- function(hours) {
  needed <- c("id","hour","state","nee","dap","heart_rate")
  stopifnot(all(needed %in% names(hours)), !anyNA(hours[c("id","hour")]),
            all(hours$hour %in% 0:23), !anyDuplicated(hours[c("id","hour")]),
            !anyNA(hours$state),all(hours$state %in% c("on","off","invalid")))
  valid <- with(hours, is.finite(dap) & dap>=20 & dap<=120 &
    is.finite(heart_rate) & heart_rate>=30 & heart_rate<=200 &
    is.finite(nee) & ((state=="on" & nee>0) | (state=="off" & nee==0)))
  x <- hours[valid,needed]
  stopifnot(nrow(x)>0L)
  x$t <- x$hour %/% 2L + 1L
  x$mVNERi <- with(x,dap/((nee+.01)*heart_rate))
  x$on <- as.integer(x$state=="on")
  x$off <- as.integer(x$state=="off")
  groups <- x[c("id","t")]
  med <- aggregate(x["mVNERi"],groups,median)
  counts <- aggregate(x[c("on","off")],groups,sum)
  z <- merge(med,counts,by=c("id","t"),sort=FALSE)
  z$y <- log10(z$mVNERi+.1)
  z[order(z$id,z$t),]
}

predict_frozen_lcmm <- function(windows, parameters) {
  stopifnot(all(c("id","t","y") %in% names(windows)), nrow(windows)>0L,
            !anyNA(windows[c("id","t","y")]),all(is.finite(windows$y)),
            all(windows$t %in% 1:12),!anyDuplicated(windows[c("id","t")]))
  coefs <- parameters$coef
  map <- parameters$map
  alpha <- c(coefs[1:5],0)
  b0 <- coefs[6:11]
  b1 <- coefs[12:17]
  b2 <- coefs[18:23]
  posterior <- lapply(split(seq_len(nrow(windows)),windows$id),function(k) {
    d <- windows[k,]
    z <- (d$t-6.5)/5.5
    mu <- outer(rep(1,nrow(d)),b0)+outer(z,b1)+outer(z^2,b2)
    covariance <- coefs[24]*matrix(1,nrow(d),nrow(d))+diag(coefs[25]^2,nrow(d))
    error <- forwardsolve(t(chol(covariance)),d$y-mu)
    log_weight <- alpha-.5*colSums(error^2)
    probability <- exp(log_weight-max(log_weight))
    probability <- probability/sum(probability)
    setNames(probability[order(map)],paste0("p_C",1:6))
  })
  probabilities <- do.call(rbind,posterior)
  data.frame(id=rownames(probabilities),
             trajectory_class=paste0("C",max.col(probabilities,ties.method="first")),
             probabilities,row.names=NULL,check.names=FALSE)
}

recalibrate_layer2 <- function(windows, frozen) {
  stopifnot(requireNamespace("lcmm",quietly=TRUE), !anyNA(windows[c("id","t","y")]))
  d <- windows[c("id","t","y")]
  d$subject_index <- match(d$id,unique(d$id))
  d$z <- (d$t-6.5)/5.5
  fit <- lcmm::hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="subject_index",
                   data=d,ng=6L,B=frozen$coef,posfix=12:25,maxiter=500L)
  stopifnot(fit$conv==1L,identical(unname(fit$best[12:25]),unname(frozen$coef[12:25])))
  list(coef=unname(fit$best),map=frozen$map)
}
