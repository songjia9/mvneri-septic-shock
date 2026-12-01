options(b11.cohort="MIMIC",b11.functions_only=TRUE)
source("修改_1/B1-1_地标增量与简化轨迹对照_20261128/scripts/analysis.R", local=TRUE)

rev <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/private"
label <- fread(file.path(rev,"MIMIC-IV_posterior.csv"),select=c("id","display"))
setnames(label,"display","mVNERi")
item <- info$MIMIC
stopifnot(nrow(label)==4863L,all(label[id %in% item$raw$id,mVNERi]==
                           match(as.character(item$raw$trajectory_class[match(label[id %in% item$raw$id,id],item$raw$id)]),paste0("C",1:6))))
ari <- function(a) {
  choose2 <- function(x) x * (x-1)/2
  p <- sum(choose2(a))
  row <- sum(choose2(rowSums(a)))
  col <- sum(choose2(colSums(a)))
  expected <- row * col / choose2(sum(a))
  (p-expected)/(.5*(row+col)-expected)
}
fits <- list(mVNERi=readRDS(file.path(rev,"MIMIC-IV_selected_model.rds"))$fit)
metrics <- list(); tables <- list(); fit_audit <- list()
for (s in c("inverse_nee","map_nee")) {
  files <- list.files(work(""),pattern=paste0("^",s,"_.*_candidate.rds$"),full.names=TRUE)
  stopifnot(length(files)>0L)
  ff <- lapply(files,readRDS)
  fit_audit[[s]] <- rbindlist(lapply(seq_along(ff),function(i) {
    f <- ff[[i]]
    p <- as.matrix(f$pprob[,paste0("prob",1:6)])
    data.table(benchmark=s, start=sub("_candidate.rds","",basename(files[i])), n=f$ns, windows=length(f$pred$obs),
      logLik=f$loglik,BIC=f$BIC,mean_posterior=mean(apply(p,1,max)),
      entropy=1+sum(p*log(pmax(p,1e-300)))/(nrow(p)*log(6)),minimum_class=min(tabulate(f$pprob$class,6)))
  }))
  fits[[s]] <- ff[[which.max(vapply(ff,function(f) f$loglik,0.0))]]
  b <- as.data.table(fits[[s]]$pprob)
  stopifnot(setequal(b$id,label$id))
  k <- label[b,on="id"]
  tab <- table(factor(k$mVNERi,1:6),factor(k$class,1:6))
  possible <- as.matrix(expand.grid(rep(list(seq_len(6L)),6L)))
  possible <- possible[apply(possible,1L,anyDuplicated)==0L,,drop=FALSE]
  overlap <- apply(possible,1L,function(v) sum(tab[cbind(v,seq_len(6L))]))
  map <- as.integer(possible[which.max(overlap),])
  label[b,on="id",(s):=map[i.class]]
  tab <- table(label$mVNERi,label[[s]])
  cells <- as.data.table(tab)
  setnames(cells,c("mVNERi","aligned_benchmark","n"))
  cells[,benchmark:=s]
  tables[[s]] <- cells
  metrics[[s]] <- data.table(benchmark=s,n=sum(tab),same=sum(diag(tab)),
    agreement=sum(diag(tab))/sum(tab),adjusted_rand=ari(tab),
    landmark_agreement=label[id %in% item$raw$id,mean(mVNERi==get(s))],
    landmark_ARI=label[id %in% item$raw$id,ari(table(mVNERi,get(s)))])
}
pub(rbindlist(metrics),"LCMM_agreement")
pub(rbindlist(tables),"LCMM_cross_classification")
pub(rbindlist(fit_audit),"LCMM_converged_starts")
terms <- item$covars
tabs <- list(); effects <- list(); tests <- list(); perf <- list()
spec <- list(Clinical_only=character(), mVNERi="mVNERi", inverse_nee="inverse_nee", map_nee="map_nee",
             mVNERi_and_inverse_nee=c("mVNERi","inverse_nee"), mVNERi_and_map_nee=c("mVNERi","map_nee"))
sets <- lapply(item$baseline,function(d) {
  d <- copy(d)
  for (name in names(fits)) {
    code <- label[[name]][match(d$id,label$id)]
    d[,(name):=factor(paste0("C",code),levels=class_names)]
  }
  d
})
for(ep in c("ICU","Hospital")) {
  y <- outcome_vars[[ep]][1]; time <- outcome_vars[[ep]][2]
  for (s in names(fits)) {
    a <- sets[[1L]][,.(n=.N, deaths=sum(get(y)), rate=mean(get(y))), by=.(class=get(s))]
    tabs[[length(tabs)+1L]] <- a[,`:=`(benchmark=s,outcome=ep)]
  }
  for (kind in c("Firth","Cox")) {
    ds <- lapply(sets,endpoint,ep=ep,kind=kind,db="MIMIC")
    l <- if(kind=="Cox") sprintf("Surv(%s,%s)",time,y) else y
    n <- nrow(ds[[1L]]); events <- sum(ds[[1L]][[y]])
    stat <- list()
    for (model in names(spec)) {
      var <- spec[[model]]
      f <- reformulate(c(var,terms),l)
      fs <- lapply(ds,fit,fm=f,kind=kind)
      if(length(var)==1L) {
        rr <- rbindlist(lapply(class_names[-1L],function(z) pool(fs,paste0(var,z),z,n)))
        effects[[length(effects)+1L]] <- rr[,`:=`(benchmark=model,outcome=ep,method=kind,events=events)]
      }
      performance <- rbindlist(lapply(seq_along(ds), function(i) {
        q <- ds[[i]]
        if (kind=="Cox") return(data.table(discrimination=concordance(fs[[i]])$concordance,
                                                brier=NA_real_))
        pr <- fs[[i]]$predict
        data.table(discrimination=as.numeric(auc(q[[y]],pr,direction="<",quiet=TRUE)),
             brier=mean((q[[y]]-pr)^2))
      }))
      perf[[length(perf)+1L]] <- performance[,.(discrimination=mean(discrimination),brier=mean(brier))][,
        `:=`(benchmark=model,outcome=ep,method=kind,n=n,events=events)]
      stat[[model]] <- if (kind=="Firth") lapply(ds,fit,fm=f,kind="Logistic") else fs
    }
    comps <- rbind(
      data.table(full=names(fits),reduced="Clinical_only"),
      data.table(full=rep(c("mVNERi_and_inverse_nee","mVNERi_and_map_nee"),each=2L),
                 reduced=c("inverse_nee","mVNERi","map_nee","mVNERi")))
    tests[[length(tests)+1L]] <- rbindlist(lapply(seq_len(nrow(comps)),function(i) {
      f <- comps$full[i]; r <- comps$reduced[i]
      likelihood_test(stat[[f]],stat[[r]])[,`:=`(full=f,reduced=r,outcome=ep,
                      method=if(kind=="Firth") "Logistic" else kind,n=n,events=events)]
    }),fill=TRUE)
  }
}
pub(rbindlist(tabs),"LCMM_landmark_class_mortality")
pub(rbindlist(effects),"LCMM_adjusted_class_effects")
pub(rbindlist(perf),"LCMM_apparent_performance")
pub(rbindlist(tests,fill=TRUE),"LCMM_nested_LRT")
