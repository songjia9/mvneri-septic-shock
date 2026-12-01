local({
  root <- "/path/to/VNERi"
  temp <- "/tmp/vneri-two-sensitivity.n8hcV7"
  project <- file.path(root,"修改_1/R1-M2_三库统一有效在药窗_LCMM")
  library(data.table)
  library(lcmm)
  setDTthreads(1L)
  ref <- readRDS(file.path(project,"private/MIMIC-IV_selected_model.rds"))
  raw_ref <- fread(file.path(project,"private/MIMIC-IV_posterior.csv"))
  grid <- seq(1,12,length.out=241)
  pgrid <- data.frame(z=(grid-6.5)/5.5)
  main <- predictY(ref$fit,newdata=pgrid,var.time="z",draws=FALSE)$pred[,order(ref$display_mapping)]
  input <- readRDS(file.path(temp,"inputs.rds"))
  by_analysis <- readRDS(file.path(temp,"fits.rds"))
  land <- fread(file.path(project,"V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"))
  outcomes <- fread(file.path(root,"数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv"),
                   select=c("stay_id","icu_death","hosp_death"))
  stopifnot(!anyDuplicated(outcomes$stay_id),setequal(raw_ref$id,unique(input$sets$c005$id)),
            nrow(land)==4540L)
  land_chk <- outcomes[land,on="stay_id",nomatch=0L]
  stopifnot(nrow(land_chk)==nrow(land),all(land_chk$icu_death==land_chk$i.icu_death),
            all(land_chk$hosp_death==land_chk$i.hosp_death))
  classes <- paste0("C",1:6)
  permutations <- function(x) {
    if (length(x)==1L) return(matrix(x,1L))
    do.call(rbind,lapply(x,function(k)cbind(k,permutations(x[x!=k]))))
  }
  ord <- permutations(1:6)
  arr <- expand.grid(t=grid,class=classes,stringsAsFactors=FALSE)
  main_curve <- as.data.table(arr)
  main_curve[,fit:=c(main)]
  choose2 <- function(x) sum(x*(x-1)/2)
  mort <- function(post,a) {
    ep <- outcomes[post[,.(id,class)],on=.(stay_id=id),nomatch=0L]
    stopifnot(nrow(ep)==nrow(post), all(ep$icu_death%in%0:1), all(ep$hosp_death%in%0:1))
    rbindlist(lapply(c("trajectory","landmark"),function(pop) {
      z <- if(pop=="landmark") ep[stay_id%in%land$stay_id] else ep
      z[,.(n=.N,ICU=sum(icu_death),Hospital=sum(hosp_death)),by=class][, `:=`(analysis=a,population=pop)]
    }))
  }
  raw_ref[,class:=classes[display]]
  empty <- list()
  for (a in names(by_analysis)) {
    f <- by_analysis[[a]]$fit
    fitted <- predictY(f,newdata=pgrid,var.time="z",draws=FALSE)$pred
    set.seed(20261127L+match(a,names(by_analysis)))
    band <- predictY(f,newdata=pgrid,var.time="z",draws=TRUE,ndraws=2000)$pred
    cost <- vapply(1:6,function(j) colMeans((main-fitted[,j])^2),numeric(6L))
    j <- ord[which.min(apply(ord,1L,function(i)sum(cost[cbind(1:6,i)]))),]
    p <- as.data.table(f$pprob)
    setnames(p,names(p)[1L],"id")
    p[,class:=classes[match(class,j)]]
    probabilities <- as.matrix(p[,paste0("prob",j),with=FALSE])
    p[,maximum_posterior:=apply(probabilities,1L,max)]
    stopifnot(setequal(p$id,input$sets[[a]]$id), all(p$class==classes[max.col(probabilities,ties.method="first")]),
              all(abs(rowSums(probabilities)-1)<1e-9),all(is.finite(band)),all(band[,7:12]<=fitted),
              all(fitted<=band[,13:18]))
    mix <- colMeans(probabilities)
    pp <- p[,.(n=.N,MPCMP=mean(maximum_posterior)),by=class][match(classes,class)]
    logp <- probabilities[probabilities>0]
    pp[, `:=`(proportion=n/nrow(p),model_probability=mix,
               OCC=(MPCMP/(1-MPCMP))/(mix/(1-mix)), raw_class=j)]
    qq <- data.table(analysis=a,logLik=f$loglik,BIC=f$BIC,APPA=mean(p$maximum_posterior),
                     entropy=1+sum(logp*log(logp))/(nrow(p)*log(6)),
                     min_MPCMP=min(pp$MPCMP),min_OCC=min(pp$OCC),min_proportion=min(pp$proportion),
                     converged=by_analysis[[a]]$converged,replications=by_analysis[[a]]$replications)
    paired <- raw_ref[p, on="id",nomatch=0L]
    stopifnot(nrow(paired)==nrow(p))
    mat <- table(factor(paired$class,levels=classes),factor(paired$i.class,levels=classes))
    ab <- choose2(mat)
    ex <- choose2(rowSums(mat))*choose2(colSums(mat))/choose2(sum(mat))
    qq[, `:=`(same=sum(diag(mat)),agreement=sum(diag(mat))/sum(mat),
               ARI=(ab-ex)/((choose2(rowSums(mat))+choose2(colSums(mat)))/2-ex))]
    mat_ari <- as.data.table(as.table(mat))
    setnames(mat_ari,c("primary","refit","n"))
    mat_ari[,fraction:=n/sum(n),by=primary]
    alt <- max(apply(ord,1L,function(i)sum(mat[cbind(1:6,i)])))/sum(mat)
    qq[,maximum_overlap_agreement:=alt]
    post <- p[,.(id,class,maximum_posterior)]
    union <- mort(post,a)
    same <- mort(raw_ref[id%in%post$id],paste0(a,"_primary_labels"))
    reg <- post[land,on=.(id=stay_id),nomatch=0L]
    stopifnot(nrow(reg)==input$flow[analysis==a,landmark],!anyNA(reg$class))
    reg[, `:=`(stay_id=id,trajectory_class=class)]
    reg[,c("id","class","maximum_posterior"):=NULL]
    dir.create(file.path(temp,"MI",a),recursive=TRUE,showWarnings=FALSE,mode="0700")
    fwrite(reg,file.path(temp,"MI",a,"raw.csv"))
    cgrid <- as.data.table(arr)
    cgrid[, `:=`(fit=c(fitted[,j]),lower=c(band[,6L+j]),upper=c(band[,12L+j]))]
    selected <- input$sets[[a]][post[,.(id,class)],on="id",nomatch=0L,allow.cartesian=TRUE]
    support <- selected[, .(observed=median(y),observed_raw=median(value),observed_n=.N),by=.(class,t)]
    empty[[a]] <- list(quality=qq,class_quality=pp,table=mat,transitions=mat_ari,
                      mortality=rbind(union,same),curves=cgrid,support=support)
  }
  output <- list(analyses=empty,flow=input$flow,main=main_curve,
                 primary_mortality=mort(raw_ref,"main"),hourly=input$hourly_change,window=input$window_change)
  saveRDS(output,file.path(temp,"summary.rds"))
  print(rbindlist(lapply(empty,`[[`,"quality")))
})
