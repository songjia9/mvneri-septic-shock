suppressPackageStartupMessages(library(lcmm))
stopifnot(length(fit$best)==25L,fit$ng==6L)
fixed <- 12:25
transfer <- function(db,tag) {
  x <- fread(file.path(model_root,"private",paste0(db,"_LCMM_input.csv")))
  x[,z:=(t-6.5)/5.5]
  long <- as.data.frame(x[,.(id,z,y)])
  stopifnot(uniqueN(x$id)==expected[[db]],!anyDuplicated(x,by=c("id","t")),
            all(x[,sum(n_on>0),by=id]$V1>=6L))
  p0 <- as.data.table(predictClass(fit,long))
  frozen <- post[[db]][p0[,.(id)],on="id"]
  stopifnot(all(frozen$class==paste0("C",map[p0$class])))
  rec <- hlme(y~z+I(z^2),mixture=~z+I(z^2),random=~1,subject="id",
              data=long,ng=6L,B=fit$best,posfix=fixed,maxiter=500)
  stopifnot(rec$conv==1L,rec$ns==expected[[db]],identical(unname(rec$best[fixed]),unname(fit$best[fixed])))
  rec$call$ng <- 6L
  p2 <- as.data.table(predictClass(rec,long))
  stopifnot(nrow(p2)==expected[[db]],!anyDuplicated(p2$id),setequal(p2$id,frozen$id))
  p2[,display:=map[class]]
  p2[,cl:=paste0("C",display)]
  class_n <- tabulate(p2$display,6L)
  lab <- setNames(sprintf("%s (n=%s)",class_levels,fmt(class_n)),class_levels)
  fig_data <- p2[,.(id,cl)][x,on="id",nomatch=0L][,
      .(n_observed=.N,observed=log10(median(value)+.1)),by=.(cl,t)]
  stopifnot(sum(fig_data$n_observed)==nrow(x))
  ticks <- data.frame(z=(1:12-6.5)/5.5)
  pred0 <- as.matrix(predictY(fit,newdata=ticks,var.time="z")$pred)
  pred2 <- as.matrix(predictY(rec,newdata=ticks,var.time="z")$pred)
  grid <- rbindlist(lapply(1:6,function(k) data.table(cl=paste0("C",map[k]),t=1:12,
                      frozen=pred0[,k],recalibrated=pred2[,k])))
  grid <- fig_data[grid,on=.(cl,t)]
  setorder(grid,cl,t)
  grid[is.na(n_observed),n_observed:=0L]
  grid[, `:=`(class_n=class_n[match(cl,class_levels)],hours=2*t-1)]
  pub(grid,paste0(db,"_Figure7A_B_curves"))
  saveRDS(rec,file.path(private,paste0(db,"_Figure7_recalibration_only.rds")))
  fwrite(p2,file.path(private,paste0(db,"_Figure7_recalibration_only_posterior.csv")))
  checks <- data.table(database=db,n=uniqueN(x$id),windows=nrow(x),frozen_LL=NA_real_,
                       recalibrated_LL=rec$loglik,iterations=rec$niter,
                       changed_class=sum(p2$cl!=frozen$class[match(p2$id,frozen$id)]),
                       max_fixed_parameter_change=max(abs(rec$best[fixed]-fit$best[fixed])))
  pub(checks,paste0(db,"_Figure7_recalibration_checks"))
  lbl <- c("Frozen MIMIC prediction","Intercept-recalibrated prediction",
           paste0(if(db=="eICU") "eICU" else "HiRID"," observed median"))
  p <- melt(grid,id.vars=c("cl","hours"),measure.vars=c("frozen","recalibrated","observed"),
            variable.name="series",value.name="value")
  p[, `:=`(series=factor(series,levels=c("frozen","recalibrated","observed"),labels=lbl),
            cl=factor(cl,levels=class_levels))]
  ggplot(p,aes(hours,value,colour=series,linetype=series))+
    geom_line(linewidth=.8,na.rm=TRUE)+geom_point(data=p[series==lbl[3L]],size=1.15,na.rm=TRUE)+
    facet_wrap(~cl,labeller=as_labeller(lab),ncol=3)+
    scale_colour_manual(values=setNames(c("#244A8F","#268047","#C45336"),lbl))+
    scale_linetype_manual(values=setNames(c("dashed","dotdash","solid"),lbl))+
    scale_x_continuous(breaks=seq(0,24,4),limits=c(0,24))+
    labs(title=paste0(db_labels[[db]]," six-class transfer: frozen and intercept-recalibrated curves"),
        x="Time (hours)",y="log10(mVNERi + 0.1)",colour=NULL,linetype=NULL,tag=tag)+
    theme_bw(base_size=13,base_family="Helvetica")+
    theme(legend.position="bottom",plot.title=element_text(face="bold",size=14),
      plot.tag=element_text(face="bold",size=20),plot.tag.position=c(0,1),
      plot.margin=margin(12,14,12,14))+
    guides(colour=guide_legend(nrow=1),linetype=guide_legend(nrow=1))
}
panel_a <- transfer("eICU","A")
panel_b <- transfer("HiRID","B")
f7 <- arrangeGrob(panel_a,panel_b,outcome_c,outcome_d,ncol=2,heights=c(7.1,7.9))
save_fig(f7,"Figure_7_external_validation",24,15)
writeLines(c("RStudio: 1",capture.output(sessionInfo())),file.path(audit,"RStudio_receipt.txt"))
cat("FIGURE 7 COMPLETE IN RSTUDIO\n")
