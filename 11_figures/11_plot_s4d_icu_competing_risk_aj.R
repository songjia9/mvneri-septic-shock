source("修改_1/V15图件更新_20261128/scripts/common.R", local=TRUE)
root <- "修改_1/V15_Fig2_Fig3与S4D_20261128"
stage <- file.path(root,"staging")
.libPaths(c("/tmp/vneri_b1_figs_rlib",.libPaths()))
stopifnot(requireNamespace("cmprsk",quietly=TRUE))
th <- theme_classic(base_family="Helvetica",base_size=13)+theme(
  plot.title=element_text(size=15,face="bold",hjust=0),plot.tag=element_text(size=20,face="bold"),
  plot.tag.position=c(0,1),axis.text=element_text(colour="#252525"),legend.position="bottom",
  plot.margin=margin(10,12,6,12),legend.key.width=unit(.34,"cm"))
m <- fread(file.path(old,"private/Figure_3_4/MIMIC_landmark.csv"))
x_m <- m[,.(time=icu_time_days,event=icu_death,class=trajectory_class)]
stopifnot(nrow(x_m)==4540L,sum(x_m$event)==1123L,all(x_m$time>0),all(x_m$event %in% 0:1))
# In this complete-status ICU cohort every live ICU exit competes with ICU death.
aj <- cmprsk::cuminc(x_m$time,ifelse(x_m$event==1L,1L,2L),factor(x_m$class,levels=classes),cencode=0L,rho=0)
test <- aj$Tests["1",]
stopifnot(test[["df"]]==5L)
ajrows <- lapply(classes,function(k){
  q <- x_m[class==k]
  q[,state:=factor(ifelse(event==1L,1L,2L),levels=0:2,labels=c("censored","death","live exit"))]
  sf <- survfit(Surv(time,state)~1,data=q,conf.int=.95,conf.type="log-log")
  j <- match("death",sf$states)
  z <- data.table(day=sf$time,p=sf$pstate[,j],lo=sf$lower[,j],hi=sf$upper[,j])
  stopifnot(all(is.finite(z$p)))
  z[!is.finite(lo),lo:=p]; z[!is.finite(hi),hi:=p]
  g <- aj[[paste(k,1)]]
  at <- max(which(g$time<=14))
  z0 <- tail(z[day<=14,p],1)
  stopifnot(isTRUE(all.equal(g$est[at],z0,tolerance=1e-12)))
  z
})
names(ajrows) <- classes
fwrite(rbindlist(ajrows,idcol="class"),file.path(root,"audit/Fig3A_AJ_points.csv"))
fwrite(data.table(endpoint="ICU death",method="Gray",chi_squared=test[["stat"]],df=test[["df"]],
                  p=pchisq(test[["stat"]],test[["df"]],lower.tail=FALSE),n=nrow(x_m),deaths=sum(x_m$event),during_display=sum(x_m$event==1L & x_m$time<=14)),
       file.path(root,"audit/Fig3A_Gray.csv"))
bearing <- function(x, ticks, title, tag, end, ci=NULL, palette=colors, min_risk=0L) {
  x[, class:=factor(class,levels=classes)]
  out_n <- x[,.(n=.N,events=sum(event)),by=class]
  labels <- setNames(sprintf("%s (n = %s)",out_n$class,fmt(out_n$n)),out_n$class)
  step <- function(k,curve) {
    stop_at <- if(min_risk>0L) min(end,sort(x[class==k,time],decreasing=TRUE)[min_risk]) else end
    before <- curve[day<=stop_at]
    before <- rbind(data.table(day=0,p=if(is.null(ci)) 1 else 0,lo=if(is.null(ci)) 1 else 0,hi=if(is.null(ci)) 1 else 0),before)
    if(tail(before$day,1)<stop_at) before <- rbind(before,copy(tail(before,1))[,day:=stop_at])
    after <- copy(head(before,-1L)); after[,day:=tail(before$day,-1L)]
    both <- rbind(before[,ord:=2L*seq_len(.N)-1L],after[,ord:=2L*seq_len(.N)])[order(ord)]
    both[,class:=factor(k,levels=classes)]
    both
  }
  if (is.null(ci)) {
    model <- survdiff(Surv(time,event)~class,data=x,rho=0)
    p <- pchisq(model$chisq,5L,lower.tail=FALSE)
    descr <- sprintf("Log-rank: χ²(5) = %.2f, %s",model$chisq,p_small(p))
    curves <- lapply(classes,function(k) {
      sf <- survfit(Surv(time,event)~1,data=x[class==k])
      data.table(day=sf$time,p=sf$surv,lo=sf$surv,hi=sf$surv)
    })
    axis <- "Survival probability"
    subtitle <- descr
    ylim <- c(0,1)
  } else {
    curves <- unname(ci)
    axis <- "ICU death cumulative incidence"
    subtitle <- sprintf("Live ICU discharge as competing event\nGray: χ²(5) = %.2f, %s",
                        test[["stat"]],p_small(pchisq(test[["stat"]],test[["df"]],lower.tail=FALSE)))
    ylim <- c(0,.6)
  }
  plot <- rbindlist(Map(step,classes,curves))
  risks <- rbindlist(lapply(classes,function(k) data.table(class=k,day=ticks,
                         at_risk=vapply(ticks,function(t) sum(x$class==k & x$time>=t),0L))))
  risks[,class:=factor(class,levels=rev(classes))]
  g <- ggplot(plot,aes(day,p,colour=class))+
    {if(!is.null(ci)) geom_ribbon(aes(ymin=lo,ymax=hi,fill=class),colour=NA,alpha=.15)}+
    geom_line(linewidth=.85)+scale_colour_manual(values=palette,labels=labels,name=NULL)+
    scale_fill_manual(values=palette,guide="none")+scale_y_continuous(labels=per)+
    scale_x_continuous(breaks=ticks,expand=expansion(mult=.025))+
    coord_cartesian(xlim=c(0,end),ylim=ylim)+
    labs(title=title,subtitle=subtitle,tag=tag,x=NULL,y=axis)+th+
    guides(colour=guide_legend(nrow=2,byrow=TRUE))
  q <- ggplot(risks,aes(day,class,label=at_risk,colour=class))+
    geom_text(size=3.4)+scale_colour_manual(values=palette)+
    scale_x_continuous(breaks=ticks,limits=c(0,end),expand=expansion(mult=.025))+
    labs(title="Number at risk",x="Days after 24-h landmark",y=NULL)+th+
    theme(legend.position="none",axis.line.y=element_blank(),axis.ticks.y=element_blank(),
          plot.title=element_text(size=11),axis.text=element_text(size=10))
  gp <- ggplotGrob(g); gr <- ggplotGrob(q)
  gp$widths <- gr$widths <- unit.pmax(gp$widths,gr$widths)
  arrangeGrob(gp,gr,ncol=1,heights=c(3.65,1.55))
}
export(bearing(copy(x_m),seq(0,14,2),"MIMIC-IV: ICU mortality",NULL,14,ajrows),"S04_D",9,8.5)

km_panel <- function(d,ticks,title,tag,show_ci) {
  d[,class:=factor(class,levels=classes)]
  stopifnot(all(d$time>0),all(d$event%in%0:1),!anyNA(d$class))
  lr <- survdiff(Surv(time,event)~class,data=d,rho=0)
  pv <- pchisq(lr$chisq,5L,lower.tail=FALSE)
  stopifnot(pv<.001)
  end <- max(ticks)
  estimates <- rbindlist(lapply(classes,function(k) {
    fit <- survfit(Surv(time,event)~1,data=d[class==k],conf.type="log-log",conf.int=.95)
    z <- data.table(day=fit$time,p=fit$surv,low=fit$lower,high=fit$upper)[day<=end]
    z <- rbind(data.table(day=0,p=1,low=1,high=1),z)
    if(tail(z$day,1)<end) z <- rbind(z,copy(tail(z,1L))[,day:=end])
    z[!is.finite(low),low:=p]; z[!is.finite(high),high:=p]
    left <- copy(head(z,-1L)); left[,day:=tail(z$day,-1L)]
    rbind(z[,r:=2L*seq_len(.N)-1L],left[,r:=2L*seq_len(.N)])[order(r)][,class:=k]
  }))
  at_risk <- rbindlist(lapply(classes,function(k) {
    data.table(class=k,day=ticks,n=vapply(ticks,function(t) sum(d$class==k & d$time>=t),0L))
  }))
  at_risk[,class:=factor(class,levels=rev(classes))]
  ns <- at_risk[day==0][match(classes,class),n]
  stopifnot(identical(ns,as.integer(lr$n)))
  key <- setNames(sprintf("%s (n = %s)",classes,fmt(ns)),classes)
  statistics <- '"Log-rank "*italic(p)*"<0.001"'
  base <- theme_classic(base_size=13,base_family="Helvetica")+
    theme(axis.text=element_text(colour="#292929"),
          plot.title=element_text(face="bold",size=16),
          plot.tag.position=c(0,1),plot.tag=element_text(face="bold",size=19))
  g <- ggplot(estimates,aes(day,p,colour=class))+
    {if(show_ci) geom_ribbon(aes(ymin=low,ymax=high,fill=class),colour=NA,alpha=.15)}+
    geom_line(linewidth=.90)+
    scale_colour_manual(values=colors,breaks=classes,labels=key,name=NULL)+
    scale_fill_manual(values=colors,guide="none")+
    scale_x_continuous(breaks=ticks,expand=expansion(mult=.025))+
    scale_y_continuous(breaks=seq(0,1,.2),labels=per,expand=expansion(mult=.025))+
    coord_cartesian(xlim=c(0,end),ylim=c(0,1))+
    annotate("label",x=end*.966,y=.957,label=statistics,parse=TRUE,hjust=1,
         size=3.65,family="Helvetica",linewidth=.42,
         label.padding=unit(.19,"lines"),label.r=unit(0,"lines"),fill="white")+
    guides(colour=guide_legend(ncol=1))+
    labs(title=title,tag=tag,y="Survival probability",x=NULL)+base+
    theme(legend.position="inside",legend.position.inside=c(.025,.025),
          legend.justification=c(0,0),legend.background=element_blank(),
          legend.key=element_blank(),legend.key.height=unit(11,"pt"),
          legend.key.width=unit(21,"pt"),legend.text=element_text(size=10.4),
          legend.margin=margin(1,3,1,1),plot.margin=margin(8,13,0,9))
  q <- ggplot(at_risk,aes(day,class,label=n,colour=class))+
    geom_text(size=3.75)+scale_colour_manual(values=colors)+
    scale_x_continuous(breaks=ticks,limits=c(0,end),expand=expansion(mult=.025))+
    labs(title="Number at risk",x="Days after 24-h landmark",y=NULL)+base+
    theme(legend.position="none",axis.line.y=element_blank(),axis.ticks.y=element_blank(),
          plot.title=element_text(size=11,margin=margin(b=2)),axis.text=element_text(size=10),
          plot.margin=margin(1,13,7,9))
  color_labels <- function(x) {
    if(inherits(x,"text")) {
      lab <- as.character(x$label)
      mark <- lab %in% classes
      if(any(mark)) {
        ink <- rep(x$gp$col,length.out=length(lab))
        ink[mark] <- colors[lab[mark]]
        x$gp$col <- ink
      }
    }
    if(length(x$children)) for(i in seq_along(x$children)) x$children[[i]] <- color_labels(x$children[[i]])
    if(length(x$grobs)) for(i in seq_along(x$grobs)) x$grobs[[i]] <- color_labels(x$grobs[[i]])
    x
  }
  a <- ggplotGrob(g); b <- color_labels(ggplotGrob(q))
  a$widths <- b$widths <- unit.pmax(a$widths,b$widths)
  fwrite(at_risk,file.path(root,"audit",paste0("Fig3",tag,"_at_risk.csv")))
  list(plot=arrangeGrob(a,b,ncol=1,heights=c(4.05,1.58)),
       statistic=data.table(panel=tag,n=nrow(d),deaths=sum(d$event),chi_squared=lr$chisq,df=5L,p=pv))
}
a <- km_panel(copy(x_m),seq(0,14,2),"MIMIC-IV: ICU survival","A",TRUE)
b <- km_panel(m[hosp_time_valid==1L,.(time=hosp_time_days,event=hosp_death,class=trajectory_class)],
              seq(0,30,5),"MIMIC-IV: Hospital survival","B",FALSE)
stopifnot(abs(a$statistic$chi_squared-134.737353153009)<1e-9,
          abs(b$statistic$chi_squared-204.630983929167)<1e-9)
fwrite(rbind(a$statistic,b$statistic),file.path(root,"audit/Fig3_logrank.csv"))
export(arrangeGrob(a$plot,b$plot,ncol=2),"Figure_03_landmark_survival",15.5,8.5,TRUE)
