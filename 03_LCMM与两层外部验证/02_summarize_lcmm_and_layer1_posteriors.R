stopifnot(Sys.getenv("RSTUDIO")=="1")
make_times <- function(time) data.frame(z=(time-6.5)/5.5)
permute <- function(a) {
  if (length(a)==1L) return(matrix(a,1L))
  do.call(rbind,lapply(a,function(a1)cbind(a1,permute(setdiff(a,a1)))))
}
map_to_previous <- function(fit,g) {
  old <- fread(file.path(previous,"候选模型_拟合轨迹.csv"))[k==g]
  k <- g
  ref <- vapply(seq_len(k),function(j) old[display==j][order(t),fit_log],numeric(111L))
  new <- as.matrix(predictY(fit,newdata=make_times(seq(1,12,length.out=111)),var.time="z")$pred)
  center <- function(m) scale(m,center=TRUE,scale=FALSE)
  e <- vapply(seq_len(k),function(j) colMeans((new-ref[,j])^2)+
                 colMeans((center(new)-center(ref)[,j])^2),numeric(k))
  choices <- permute(seq_len(k))
  error <- apply(choices,1L,function(o)sum(e[cbind(o,seq_len(k))]))
  map <- integer(k)
  map[choices[which.min(error),]] <- seq_len(k)
  map
}
probabilities <- function(post,k,map) {
  p <- as.data.table(post)
  prob <- as.matrix(p[,paste0("prob",seq_len(k)),with=FALSE])
  stopifnot(!anyDuplicated(p$id),all(is.finite(prob)),all(prob>=0 & prob<=1),
            max(abs(rowSums(prob)-1))<1e-8,all(p$class==max.col(prob,ties.method="first")))
  p[, `:=`(display=map[class], maximum_posterior=apply(prob,1L,max))]
  reordered <- as.data.table(prob[,order(map),drop=FALSE])
  setnames(reordered,paste0("p_C",seq_len(k)))
  cbind(p[,.(id,display,maximum_posterior)],reordered)
}
quality_stats <- function(p,k) {
  tab <- tabulate(p$display,nbins=k)
  by_class <- p[,.(appa=mean(maximum_posterior),n_posterior_08=sum(maximum_posterior>=.8)),by=display]
  by_class <- by_class[data.table(display=seq_len(k)),on="display"]
  by_class[, `:=`(n=tab,fraction=tab/nrow(p))]
  pr <- as.matrix(p[,paste0("p_C",seq_len(k)),with=FALSE])
  list(by_class=by_class,summary=p[,.(n=.N,APPA=mean(maximum_posterior),
     min_class_APPA=if(anyNA(by_class$appa)) NA_real_ else min(by_class$appa),
     min_class_fraction=min(by_class$fraction),entropy=1+sum(pr[pr>0]*log(pr[pr>0]))/(.N*log(k)),
     posterior_08=sum(maximum_posterior>=.8))])
}
results <- lapply(2:7,function(g) {
  scans <- scores[k==g]
  all_fits <- fits[k==g & conv==1L & is.finite(logLik)][order(-logLik,run)]
  if (!nrow(all_fits)) {
    return(list(summary=data.table(k=g,patients=nrow(unique(d["id"])),windows=nrow(d),
        converged_runs=0L,eligible=FALSE,reason="No converged candidate")))
  }
  best <- all_fits[1L,run]
  reps <- all_fits[abs(logLik-max(logLik))<=.001,.N]
  f <- readRDS(priv(sprintf("refit_K%d_%02d.rds",g,best)))$fit
  f$call$ng <- g
  n <- f$ns
  stopifnot(f$conv==1L,f$ng==g,n==4863L,
            abs(f$BIC-(-2*f$loglik+length(f$best)*log(n)))<1e-8)
  map <- map_to_previous(f,g)
  p <- probabilities(f$pprob,g,map)
  stopifnot(setequal(p$id,d$id))
  q <- quality_stats(p,g)
  x <- q$summary
  flags <- c(if (reps<2L) "Best solution not replicated",
             if (x$APPA<.85) "APPA below 0.85",
             if (is.na(x$min_class_APPA) || x$min_class_APPA<.70) "Minimum class APPA below 0.70",
             if (x$min_class_fraction<.05) "Smallest class below 5%")
  summary <- data.table(k=g,patients=n,windows=nrow(d),logLik=f$loglik,BIC=f$BIC,
       APPA=x$APPA,min_class_APPA=x$min_class_APPA,min_class_fraction=x$min_class_fraction,
       entropy=x$entropy,screened_random_starts=nrow(scans),full_runs=fits[k==g,.N],
       converged_runs=nrow(all_fits),replicated_runs=reps,
       eligible=length(flags)==0L,reason=paste(flags,collapse=" | "))
  list(summary=summary,fit=f,map=map,post=p)
})
tab <- rbindlist(lapply(results,`[[`,"summary"),fill=TRUE)
chosen <- tab[eligible==TRUE][order(BIC)][1L,k]
tab[,selected:=!is.na(chosen) & k==chosen]
pub(tab,"MIMIC-IV_2至7类模型比较")
stopifnot(length(chosen)==1L,!is.na(chosen))
winner <- results[[chosen-1L]]
L("Selected",chosen,"classes, refit and verified")
atomic(list(fit=winner$fit,display_mapping=winner$map),priv("MIMIC-IV_selected_model.rds"))

f <- winner$fit
pcols <- paste0("prob",seq_len(chosen))
frozen_verify <- function(x) {
  time_data <- as.data.frame(x[,.(id,z=(t-6.5)/5.5,y)])
  p <- as.data.table(predictClass(f,newdata=time_data))
  frozen <- hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
                 data=time_data,ng=chosen,B=f$best,maxiter=0)
  stopifnot(identical(unname(frozen$best),unname(f$best)))
  independent <- as.data.table(frozen$pprob)[p[,.(id)],on="id"]
  diff <- max(abs(as.matrix(independent[,..pcols])-as.matrix(p[,..pcols])))
  stopifnot(diff<1e-10,all(p$class==independent$class),setequal(p$id,x$id))
  list(post=probabilities(p,chosen,winner$map), max_diff=diff)
}
prior <- fread(file.path(previous,"private",sprintf("K%d_posterior.csv",chosen)),select=c("id","display"))
same <- merge(prior,winner$post[,.(id,display)],by="id",suffixes=c("_previous","_new"))
stopifnot(nrow(same)==4863L)
pub(same[,.(n=.N,n_same=sum(display_previous==display_new),same_percent=100*mean(display_previous==display_new))],
    "MIMIC-IV_与4871例模型标签对照")
transfer_results <- lapply(names(cohorts),function(database) {
  x <- cohorts[[database]]$x
  pred <- frozen_verify(x)
  if (database=="MIMIC-IV") {
    prior <- winner$post[pred$post[,.(id)],on="id"]
    prob_cols <- paste0("p_C",seq_len(chosen))
    stopifnot(all(prior$display==pred$post$display),
              max(abs(as.matrix(prior[,..prob_cols])-as.matrix(pred$post[,..prob_cols])))<1e-10)
  }
  fwrite(pred$post,priv(paste0(database,"_posterior.csv")))
  q <- quality_stats(pred$post,chosen)
  support <- pred$post[,.(id,display)][x,on="id",nomatch=0L][,
     .(n_valid=.N,only_on=sum(n_on>0 & n_off==0),only_off=sum(n_on==0 & n_off>0),
       mixed=sum(n_on>0 & n_off>0),observed_median=median(value)),by=.(display,t)]
  support <- support[CJ(display=seq_len(chosen),t=1:12),on=.(display,t)]
  for (col in c("n_valid","only_on","only_off","mixed")) set(support,which(is.na(support[[col]])),col,0L)
  support <- q$by_class[,.(display,class_n=n)][support,on="display"]
  support[, database:=database]
  q$summary[, `:=`(database=database,max_posterior_difference=pred$max_diff)]
  q$by_class[, database:=database]
  L(database,"frozen scores verified, N =",nrow(pred$post))
  list(summary=q$summary,by_class=q$by_class,support=support)
})
public_summary <- rbindlist(lapply(transfer_results,`[[`,"summary"))
public_classes <- rbindlist(lapply(transfer_results,`[[`,"by_class"))
pub(public_summary,"三库分类质量")
pub(public_classes,"三库类人数与后验概率")
curve <- as.data.table(as.matrix(predictY(f,newdata=make_times(1:12),var.time="z")$pred))
setnames(curve,as.character(winner$map))
curve[, t:=1:12]
curve <- melt(curve,id.vars="t",variable.name="display",value.name="fitted_log10")
curve[, `:=`(display=as.integer(as.character(display)),fitted_mVNERi=10^fitted_log10-.1)]
support <- curve[rbindlist(lapply(transfer_results,`[[`,"support")),on=.(display,t)]
stopifnot(nrow(support)==3L*chosen*12L,
          all(support$n_valid==support$only_on+support$only_off+support$mixed),
          all(support$class_n>=support$n_valid))
pub(support,"三库冻结曲线与逐窗观测覆盖")
writeLines(c(paste("Selected classes:",chosen), "Frozen transfer verified to within 1e-10",
             paste("RStudio:",Sys.getenv("RSTUDIO"))),file.path(out,"完成核验.txt"))
L("REFIT AND FROZEN TRANSFER COMPLETE")
