source("修改_1/V15图件更新_20261128/scripts/common.R")
.libPaths(c("/tmp/vneri_b1_figs_rlib",.libPaths()))
stopifnot(requireNamespace("cmprsk",quietly=TRUE))
th <- theme_classic(base_family="Helvetica",base_size=13)+theme(
  plot.title=element_text(size=15,face="bold",hjust=0),plot.tag=element_text(size=20,face="bold"),
  plot.tag.position=c(0,1),axis.text=element_text(colour="#252525"),legend.position="bottom",
  plot.margin=margin(10,12,6,12),legend.key.width=unit(.34,"cm"))
m <- fread(file.path(old,"private/Figure_3_4/MIMIC_landmark.csv"))
e <- fread(file.path(old,"private/Figure_3_4/eICU_landmark.csv"))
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
a <- bearing(copy(x_m),seq(0,14,2),"MIMIC-IV: ICU mortality","A",14,ajrows)
b <- bearing(m[hosp_time_valid==1L,.(time=hosp_time_days,event=hosp_death,class=trajectory_class)],
             seq(0,30,5),"MIMIC-IV: Hospital survival","B",30)
export(arrangeGrob(a,b,ncol=2),"Figure_03_landmark_survival",15.5,8.5,TRUE)
export(bearing(copy(x_m),seq(0,14,2),"MIMIC-IV: ICU mortality",NULL,14,ajrows),"S04_D",9,8.5)
s7a <- bearing(e[,.(time=icu_time_days,event=icu_death,class=trajectory_class)],seq(0,30,5),
               "eICU-CRD: ICU Survival","A",30,palette=original_colors,min_risk=5L)
s7e <- e[!is.na(hospital_death) & hosp_time_days>0 & hospital_time_conflict==0]
stopifnot(nrow(s7e)==560L,sum(s7e$hospital_death)==205L)
s7b <- bearing(s7e[,.(time=hosp_time_days,event=hospital_death,class=trajectory_class)],
               seq(0,30,5),"eICU-CRD: Hospital Survival","B",30,palette=original_colors,min_risk=5L)
hirid <- fread(file.path(audit,"HiRID_ICU_crude_mortality_Wilson.csv")); h <- hirid
th_out <- th
stopifnot(sum(h$n_known)==1842L,sum(h$deaths)==349L)
code <- block(file.path(old,"scripts/mortality_and_outcomes.R"),"lim <- max(50","pub(hirid")
class_levels <- classes; class_colors <- original_colors
code <- sub_all(code,c('tag="D"'='tag="C"'))
eval(parse(text=code))
s7c <- outcome_d+labs(subtitle="Full known-outcome cohort (n = 1,842)")
export(arrangeGrob(s7a,s7b,s7c,ncol=1,heights=c(1.05,1.05,.7)),"S07",10,18)
