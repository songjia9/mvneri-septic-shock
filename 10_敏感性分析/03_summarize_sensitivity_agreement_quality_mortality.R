local({
  stopifnot(Sys.getenv("RSTUDIO")=="1")
  suppressPackageStartupMessages({library(data.table);library(lcmm)})
  out <- "修改_1/R1-M2_新版十项敏感性分析"
  project <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  canon <- readRDS(file.path(project,"private/MIMIC-IV_selected_model.rds"))
  v8 <- readRDS("数据和代码/model4871_refresh_20261018/inputs/model_ng6_4871_aligned.rds")
  flow <- fread(file.path(out,"results/analysis_populations_refits.csv"))
  audit <- fread(file.path(out,"results/LCMM_fit_summary.csv"))
  post <- fread(file.path(project,"private/MIMIC-IV_posterior.csv"))
  land <- fread(file.path(project,"V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"))
  endpoint <- fread("数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv",
                    select=c("stay_id","icu_death","hosp_death"))
  stopifnot(nrow(post)==4863L,nrow(land)==4540L,v8$ns==4871L,
            all(post$id%in%endpoint$stay_id),all(post$id%in%v8$pprob$stay_id))
  comp <- endpoint[land,on="stay_id"]
  stopifnot(all(comp$icu_death==comp$i.icu_death),all(comp$hosp_death==comp$i.hosp_death))
  t <- seq(1,12,length.out=241)
  z <- data.frame(z=(t-6.5)/5.5)
  cls <- paste0("C",1:6)
  prs <- paste0("p_",cls)
  pnames <- paste0("prob",1:6)
  primary_order <- order(canon$display_mapping)
  reference <- predictY(canon$fit,newdata=z,var.time="z",draws=FALSE)$pred[,primary_order]
  permute <- function(x){
    if(length(x)==1L)return(matrix(x,1L))
    do.call(rbind,lapply(x,function(k)cbind(k,permute(x[x!=k]))))
  }
  permutations <- permute(1:6)
  read_fit <- function(a) readRDS(file.path(out,"private",a,"model_selected.rds"))
  learned <- setNames(lapply(flow$analysis,read_fit),flow$analysis)
  fitted <- c(list(main=canon$fit),learned,list(v8_frozen=v8))
  curve_sets <- list()
  posts <- list()
  quality <- list()
  class_quality <- list()
  alignment <- list()
  for (a in names(fitted)) {
    fit <- fitted[[a]]
    g <- if(a=="v8_frozen") data.frame(t=t) else z
    vtime <- if(a=="v8_frozen") "t" else "z"
    set.seed(20261124L+match(a,names(fitted)))
    predictions <- predictY(fit,newdata=g,var.time=vtime,draws=TRUE,ndraws=2000)$pred
    cmp <- predictY(fit,newdata=g,var.time=vtime,draws=FALSE)$pred
    cost <- vapply(1:6,function(j) colMeans((reference-cmp[,j])^2),numeric(6L))
    row_cost <- function(x)sum(cost[cbind(1:6,x)])
    ix <- if(a=="main") primary_order else if(a=="v8_frozen") 1:6 else
      unname(permutations[which.min(apply(permutations,1,row_cost)),])
    alignment[[a]] <- data.table(analysis=a,class=cls,raw_class=ix,shape_mse=cost[cbind(1:6,ix)])
    curve_sets[[a]] <- rbindlist(lapply(1:6,function(j) data.table(
      analysis=a,class=cls[j],t=t,fit=cmp[,ix[j]],lower=predictions[,6L+ix[j]],upper=predictions[,12L+ix[j]])))
    p <- as.data.table(fit$pprob)
    setnames(p,names(p)[1L],"id")
    if(a=="v8_frozen") p <- p[id%in%post$id]
    p[, class := match(class,ix)]
    probabilities <- as.matrix(p[,pnames,with=FALSE])[,ix,drop=FALSE]
    stopifnot(!anyDuplicated(p$id),all(p$class==max.col(probabilities,ties.method="first")),
              all(is.finite(probabilities)),max(abs(rowSums(probabilities)-1))<1e-8)
    post_ordered <- as.data.table(probabilities)
    setnames(post_ordered,prs)
    u <- cbind(p[,.(id,class=cls[class],maximum_posterior=apply(probabilities,1L,max))],post_ordered)
    if(a=="main"){
      j <- match(u$id,post$id)
      archived_probabilities <- as.matrix(post[j, ..prs])
      stopifnot(all(u$class==cls[post$display[j]]),
                max(abs(u$maximum_posterior-post$maximum_posterior[j]))<1e-8,
                max(abs(probabilities-archived_probabilities))<1e-12)
    }
    posts[[a]] <- u
    n <- nrow(u)
    count <- tabulate(match(u$class,cls),nbins=6)
    appa <- vapply(cls,function(k)mean(u[class==k,maximum_posterior]),numeric(1))
    mixing <- colMeans(probabilities)
    vs <- function(x) x/(1-x)
    stats <- data.table(analysis=a,class=cls,n=count,class_percent=100*count/n,
                        MPCMP=appa,mean_model_probability=mixing,
                        OCC=vs(appa)/vs(mixing),OCC_assigned=vs(appa)/vs(count/n))
    class_quality[[a]] <- stats
    logp <- probabilities[probabilities>0]
    quality[[a]] <- data.table(analysis=a,patients=n,model_fit_patients=fit$ns,logLik=fit$loglik,BIC=fit$BIC,
                          APPA=mean(u$maximum_posterior),entropy=1+sum(logp*log(logp))/(n*log(6)),
                          min_MPCMP=min(appa),min_OCC=min(stats$OCC),min_class_percent=min(stats$class_percent),
                          converged=fit$conv,classification_gate=mean(u$maximum_posterior)>=.85 &&
                            all(appa>=.70) && min(stats$class_percent)>=5)
  }
  n8 <- nrow(posts$v8_frozen)
  stopifnot(n8==4863L)
  flow <- rbind(data.table(analysis="main",source=4863L,trajectory=4863L,landmark=4540L,
                           windows=54132L),flow,
                data.table(analysis=c("v8_frozen","posterior_weighted"),source=c(4863L,4540L),
                  trajectory=c(4863L,4540L),landmark=c(4540L,4540L),windows=NA_integer_))
  zq <- merge(rbindlist(quality),audit[,.(analysis,n_screened,n_full,replications)],all.x=TRUE,by="analysis",sort=FALSE)
  choose2 <- function(x)sum(x*(x-1)/2)
  match_results <- lapply(setdiff(names(posts),"main"),function(a){
    pairs <- posts$main[,.(id,primary_class=class)][posts[[a]][,.(id,sensitivity_class=class)],on="id",nomatch=0L]
    mat <- table(factor(pairs$primary_class,cls),factor(pairs$sensitivity_class,cls))
    total <- choose2(nrow(pairs))
    aa <- choose2(rowSums(mat)); bb <- choose2(colSums(mat)); ex <- aa*bb/total
    vals <- as.data.table(as.table(mat))
    setnames(vals,c("primary_class","sensitivity_class","n"))
    list(matrix=vals[,analysis:=a],summary=data.table(analysis=a,common_n=nrow(pairs),
         same=sum(diag(mat)),agreement=sum(diag(mat))/nrow(pairs),
         ARI=(choose2(mat)-ex)/((aa+bb)/2-ex)))
  })
  mortality <- rbindlist(lapply(names(posts),function(a){
    pop <- posts[[a]][,.(id,class)]
    observed <- endpoint[pop,on=.(stay_id=id)]
    stopifnot(nrow(observed)==nrow(pop),!anyNA(observed$icu_death),!anyNA(observed$hosp_death))
    rbindlist(lapply(c("all_trajectory","landmark"),function(k){
      if(k=="landmark") observed <- observed[stay_id%in%land$stay_id]
      observed[,.(n=.N,icu_deaths=sum(icu_death),hospital_deaths=sum(hosp_death),
                   icu_mortality=mean(icu_death),hospital_mortality=mean(hosp_death)),
                by=class][, `:=`(analysis=a,population=k)]
    }))
  }))
  write <- function(x,name) fwrite(x,file.path(out,"results",paste0(name,".csv")),na="")
  write(flow,"analysis_populations")
  write(zq,"Table_S21_classification_summary")
  write(rbindlist(class_quality),"Table_S22_classification_by_class")
  write(rbindlist(lapply(match_results,`[[`,"summary")),"Table_S23_classification_agreement")
  write(rbindlist(lapply(match_results,`[[`,"matrix")),"classification_transitions")
  write(rbindlist(alignment),"class_alignment")
  write(rbindlist(curve_sets),"trajectory_predictions_95CI")
  write(mortality,"mortality_by_class_population")
  # Retain the exact primary payload already used in the completed weighted fits.
  post[, class := cls[display]]
  posts$main <- post
  saveRDS(posts,file.path(out,"private/ordered_posteriors.rds"))
  cat("Sensitivity flows, models, posterior diagnostics and crude mortality tables complete.\n")
})
