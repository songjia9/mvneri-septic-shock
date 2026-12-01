source("修改_1/V15图件更新_20261128/scripts/common.R")
# Cohort flow and offsets come from the audited source/landmark splits.
a <- fread("修改_1/B1-2_选择偏倚与中心聚类_20261128/results/source_exclusion_overlap.csv")
counts <- data.table(db=c("MIMIC-IV","eICU-CRD","HiRID"),sepsis=c(37511,12469,19410),
                     shock=c(7795,2237,4746),trajectory=c(4863,609,1877),landmark=c(4540,576,1563))
stopifnot(all(a[,sum(N),by=database][counts,on=.(database=db),V1==shock]))
excluded <- list(
  c("Vasopressor duration < 12 h"=2910,"Initial screen: < 6 valid windows"=14,"< 6 valid on-treatment windows"=8),
  c("First shock ICU stay not identified"=2,"Vasopressor duration < 12 h"=576,
    "Initial screen: < 6 valid windows"=683,"< 6 valid on-treatment windows"=367),
  c("Initial screen: < 6 valid windows"=2666,"< 12 positive-dose hours"=176,
    "Trajectory assignment unavailable"=2,"< 6 valid on-treatment windows"=25))
pct_excluded <- function(x,n) sprintf("n = %s, %s",fmt(x),ifelse(100*x/n<.1 & x>0,"<0.1%",sprintf("%.1f%%",100*x/n)))
plot_flow <- function() {
  gs <- list(rectGrob(gp=gpar(fill="white",col=NA)))
  put <- function(g) gs[[length(gs)+1L]] <<- g
  box <- function(x,y,w,h,label,bold=FALSE,size=12) {
    put(rectGrob(x,y,w,h,gp=gpar(fill="white",col="#212121",lwd=1.1)))
    put(textGrob(label,x,y,gp=gpar(fontsize=size,fontfamily="Helvetica",fontface=if(bold) "bold" else "plain",lineheight=1.35)))
  }
  arrow_line <- function(x,y,xx,yy) put(segmentsGrob(x,y,xx,yy,
     arrow=arrow(type="closed",length=unit(.078,"in")),gp=gpar(col="#212121",fill="#212121",lwd=1.1)))
  step <- function(title,n) paste0(title,"\n(n = ",fmt(n),")")
  foot <- function(k,x,n) paste0(k," (",pct_excluded(x,n),")")
  for(i in 1:3) {
    r <- counts[i]; x <- .1667+(i-1)*.3333
    pct_n <- r$shock
    stopifnot(pct_n-sum(excluded[[i]])==r$trajectory)
    headline <- c("MIMIC-IV v3.1","eICU-CRD v2.0","HiRID v1.1.1")[i]
    box(x,.94,.305,.085,paste(headline,c("Development cohort","External validation cohort 1","External validation cohort 2")[i],sep="\n"),TRUE,15)
    box(x,.823,.265,.078,step(if(i==3L) "Adult sepsis ICU admissions" else "Adult sepsis patients at first ICU admission",r$sepsis),size=13)
    box(x,.710,.265,.075,step(if(i==3L) "Septic shock ICU admissions" else "Septic shock patients",pct_n),size=13)
    arrow_line(x,.8975,x,.862);arrow_line(x,.784,x,.7475)
    put(segmentsGrob(x-.142,.6725,x-.142,.410,gp=gpar(col="#212121",lwd=1.1)))
    put(segmentsGrob(x-.142,.6725,x,.6725,gp=gpar(col="#212121",lwd=1.1)))
    arrow_line(x-.142,.410,x,.410)
    ee <- excluded[[i]]
    box(x+.016,.55,.270,.183,paste(c("Excluded",foot(names(ee),ee,pct_n)),collapse="\n"),size=11)
    arrow_line(x-.142,.55,x-.119,.55)
    box(x,.370,.265,.080,paste0(step("Trajectory cohort",r$trajectory),if(i==2L) "  ·  41 hospitals" else ""),TRUE,13)
    early <- a[database==r$db & stage=="Included trajectory" & exit_flag=="Early or unmonitored"]
    lab <- if(i<3L) {
      c(foot("Died by 24 h",early[early_typ=="Death",N],pct_n),
        foot("Alive ICU discharge by 24 h",early[early_typ=="Live ICU exit",N],pct_n))
    } else c(foot("No monitoring at or after 24 h",early$N,pct_n),foot("Missing ICU outcome",35,pct_n))
    box(x+.016,.238,.270,.112,paste(lab,collapse="\n"),size=11)
    put(segmentsGrob(x-.142,.330,x-.142,.144,gp=gpar(col="#212121",lwd=1.1)))
    put(segmentsGrob(x-.142,.330,x,.330,gp=gpar(col="#212121",lwd=1.1)))
    arrow_line(x-.142,.238,x-.119,.238);arrow_line(x-.142,.144,x,.144)
    box(x,.110,.265,.068,step(if(i==3L) "Approximate 24-h landmark" else "24-h ICU landmark",r$landmark),TRUE,13)
    if(i==1L) {
      arrow_line(x,.076,x,.057)
      box(x,.030,.285,.054,"eMAR analysis: n = 2,040\nExcluded: n = 2,500 (32.1% of shock source)",size=10)
    } else if(i==2L) {
      arrow_line(x,.076,x,.057)
      box(x,.030,.285,.054,"Hospital survival analysis: n = 560\nExcluded: n = 16 (0.7% of shock source)",size=10)
    }
  }
  put(textGrob("Exclusion percentages use the septic shock source in each cohort.",
               x=.829,y=.031,gp=gpar(fontsize=9,fontfamily="Helvetica",col="#444444")))
  do.call(grobTree,gs)
}
export(plot_flow(),"Figure_01_cohort_flow",19,10.5,TRUE)

pred <- fread(file.path(audit,"Figure_2_S2_predictions.csv"))
n <- fread(file.path(project,"private/MIMIC-IV_posterior.csv"))[,.N,by=display][order(display),N]
names_pheno <- c("Early Declining-then-Rising","Early Rising-then-Declining","Persistent Low",
                 "Rapid Decline","Early Vasopressor Weaning","Gradual Rise")
labels <- setNames(paste0(classes,": ",names_pheno," (n = ",fmt(n),")"),classes)
obs <- fread(file.path(project,"private/MIMIC-IV_LCMM_input.csv"))
post <- fread(file.path(project,"private/MIMIC-IV_posterior.csv"),select=c("id","display"))
obs <- post[obs,on="id",nomatch=0L][,.(m=median(value),q1=quantile(value,.25),q3=quantile(value,.75)),
                                     by=.(Class=paste0("C",display),t)]
obs[,shift:=t+c(-.15,-.09,-.03,.03,.09,.15)[match(Class,classes)]]
g2 <- ggplot(pred,aes(t,v,colour=Class))+
  geom_ribbon(aes(ymin=vl,ymax=vh,fill=Class),alpha=.13,colour=NA)+geom_line(linewidth=1.1)+
  geom_linerange(data=obs,aes(x=shift,ymin=q1,ymax=q3,colour=Class),inherit.aes=FALSE,alpha=.52,linewidth=.35)+
  geom_point(data=obs,aes(shift,m,colour=Class),inherit.aes=FALSE,size=1.5)+
  scale_colour_manual(values=colors,labels=labels)+scale_fill_manual(values=colors,guide="none")+
  scale_y_log10(breaks=c(.5,1,2,5,10,20,50,100),labels=fmt)+
  scale_x_continuous(breaks=1:12,labels=paste0(seq(0,22,2),"–",seq(2,24,2)," h"))+
  labs(title="Six mVNERi trajectories in MIMIC-IV",x="Time after vasopressor initiation",y="mVNERi",
       colour=NULL,caption="Points and vertical bars show observed medians and IQRs. Bands show pointwise 95% confidence intervals for fitted means.")+
  guides(colour=guide_legend(nrow=2,byrow=TRUE))+
  theme_classic(base_family="Helvetica",base_size=14)+
  theme(legend.position="bottom",plot.title=element_text(size=20),axis.text=element_text(colour="#333333"))
export(g2,"Figure_02_trajectories_support",16,8.4,TRUE)

z4 <- fread(file.path(published,"统计结果/V15_Figure_4_values.csv"))
stopifnot(nrow(z4)==70L,all(is.finite(z4$lower)),nrow(z4[grepl("^HiRID",database) & model=="Model3"])==0L)
plot4 <- block("Manuscript_results_20261029/scripts/plot_figure4_OR.R","db4<-","ggsave")
plot4 <- plot4[!startsWith(plot4,"stopifnot")]
plot4 <- sub_all(plot4,c("'C4','C6'"="'C5','C6'","class!='C5'"="class!='C4'", "class=='C5'"="class=='C4'",
                         "Reference: C5"="Reference: C4","xx<-c(.20,.47,.74)"="xx<-c(.045,.385,.725)",
                         "textGrob(db4[k],xx+.02,.5"="textGrob(key_counts[k],xx+.02,.5",
                         "fontsize=12,fontfamily='Helvetica'"="fontsize=10,fontfamily='Helvetica'",
                         "heights=c(.45,9.33,.35,.4)"="heights=c(.45,9.33,.35,.60)"))
plot4[startsWith(plot4,"xlo4")] <- "xlo4<-min(.008,min(z4$lower)*.78)"
plot4[startsWith(plot4,"xhi4")] <- "xhi4<-max(2.2,max(z4$upper)*1.08)"
plot4[startsWith(plot4,"br4")] <- "br4<-c(.005,.01,.02,.05,.1,.25,.5,1,2,5,10);br4<-br4[br4>=xlo4 & br4<=xhi4]"
hit <- which(startsWith(trimws(plot4),"pg<-"))
plot4[hit] <- paste0(' if(ep=="icu" && md=="Model3") q<-q+annotate("text",x=.03,y=.62,label="HiRID: Model 2 only",hjust=0,colour="#2A8B70",size=3.1); ',trimws(plot4[hit]))
key_counts <- c("MIMIC-IV\nICU deaths/N: 1,123/4,540   Hospital: 1,366/4,540",
                "eICU-CRD\nICU deaths/N: 166/576   Hospital: 205/560",
                "HiRID\nICU deaths/N: 281/1,563")
eval(parse(text=plot4))
export(p4,"Figure_04_logistic_forest",17.5,11.5,TRUE)

m5 <- fread(file.path(old,"tables/Figure_5_support_patterns_by_class.csv"))
support <- function(ep,col,title) {
  # Alluvial panels use only class–support and support–outcome counts.
  a <- m5[rep(seq_len(.N),patients)]
  a[,(ep):=unlist(Map(function(n,d) c(rep(1L,d),rep(0L,n-d)),m5$patients,m5[[col]]))]
  make_alluvial(a,ep,title)
}
src <- file.path(old,"scripts/Figure_5_support_intensity.R")
s <- block(src,"  levels_intensity","  raw[, treatment_intensity")
s <- sub_all(s,c('ifelse(middle & nodes$name=="Highest (3)",1.7,3.1)'='ifelse(middle & nodes$name=="Highest (3)",2.6,3.1)',
                 '"Treatment intensity"'='"First-24-h organ-support intensity"'))
eval(parse(text=s))
export(arrangeGrob(support("icu_death","icu_deaths","ICU outcome"),
   support("hosp_death","hospital_deaths","hospital outcome"),ncol=2),"Figure_05_support_intensity",24,8.5,TRUE,dpi=600)

transfer_panel <- function(db,tag) {
  db_labels <- c(eICU="eICU-CRD",HiRID="HiRID")
  class_levels <- classes
  grid <- fread(file.path(audit,paste0(db,"_Figure7A_B_curves.csv")))
  sizes <- unique(grid[,.(cl,class_n)])
  lab <- setNames(sprintf("%s (n = %s)",sizes$cl,fmt(sizes$class_n)),sizes$cl)
  code <- block(file.path(old,"scripts/figure7_transfer.R"),"  lbl <-","panel_a <-")
  code <- head(code,-1L)
  code <- gsub('if(db=="eICU") "eICU"','if(db=="eICU") "eICU-CRD"',code,fixed=TRUE)
  g <- eval(parse(text=code))
  g + coord_cartesian(ylim=shared)+scale_y_continuous(breaks=seq(-.5,2.5,.5))
}
shared <- range(rbindlist(lapply(c("eICU","HiRID"),function(db)
  fread(file.path(audit,paste0(db,"_Figure7A_B_curves.csv")))))[,.(frozen,recalibrated,observed)],na.rm=TRUE)
shared <- c(floor(shared[1]*2)/2,ceiling(shared[2]*2)/2)
export(arrangeGrob(transfer_panel("eICU","A"),transfer_panel("HiRID","B"),ncol=1),
       "Figure_06_external_validation",12,14,TRUE)
