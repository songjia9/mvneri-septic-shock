suppressPackageStartupMessages({library(survival);library(openxlsx)})
m <- fread("数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv",
  select=c("stay_id","icu_death","hosp_death"))
setnames(m,c("stay_id","hosp_death"),c("id","hospital_death"))
e <- fread(file.path(refresh,"eicu/trajectory_eligible.csv"),
  select=c("patientunitstayid","icu_death","hospital_death","landmark_in_icu",
           "tv_offset","unitdischargeoffset","hospitaldischargeoffset","hospital_time_conflict"))
setnames(e,"patientunitstayid","id")
h <- fread(file.path(refresh,"inputs/hirid_validation_cohort_summary_1902.csv"),
          select=c("patientid","icu_death"))
setnames(h,"patientid","id")
h[,hospital_death:=NA_integer_]
record <- list("MIMIC-IV"=m, "eICU"=e, "HiRID"=h)
raw <- setNames(lapply(db_keys,function(db) {
  x <- record[[db]]
  s <- post[[db]][,.(id,class)]
  stopifnot(!anyDuplicated(x$id),all(s$id %in% x$id))
  z <- x[s,on="id"]
  stopifnot(all(is.na(z$icu_death) | z$icu_death %in% 0:1),
            all(is.na(z$hospital_death) | z$hospital_death %in% 0:1))
  z
}),db_keys)
endpoints <- c(icu_death="ICU mortality",hospital_death="Hospital mortality")
crude <- rbindlist(lapply(db_keys,function(db) {
  rbindlist(lapply(names(endpoints),function(endpoint) {
    x <- raw[[db]]
    x <- rbind(x[,.(class="Overall",event=get(endpoint))],x[,.(class,event=get(endpoint))])
    stats <- x[,.(n_cohort=.N,n_known=sum(!is.na(event)),n_missing=sum(is.na(event)),
                   deaths=if(all(is.na(event))) NA_integer_ else sum(event,na.rm=TRUE)),by=class]
    stats[, `:=`(database=db_labels[[db]],outcome=endpoint,
      mortality_percent=100*deaths/n_known)]
    stats[, endpoint:=unname(endpoints[stats$outcome])]
    stats
  }))
}))
setcolorder(crude,c("database","class","outcome","endpoint","n_cohort","n_known","n_missing","deaths","mortality_percent"))
stopifnot(nrow(crude)==42L,all(crude$n_cohort==crude$n_known+crude$n_missing),
          all(crude[database=="HiRID" & outcome=="hospital_death",n_known]==0L))
for(db in unname(db_labels)) for(v in names(endpoints)) {
  z <- crude[database==db & outcome==v]
  stopifnot(sum(z[class!="Overall",n_known])==z[class=="Overall",n_known],
    sum(z[class!="Overall",deaths],na.rm=TRUE)==sum(z[class=="Overall",deaths],na.rm=TRUE))
}
pub(crude,"crude_mortality_full_cohorts")

# Share this 216-row table across the workbook and audit.
w <- coverage[,.(database=unname(db_labels[database]),class=paste0("C",display),
  window_start_h=2*(t-1L),window_end_h=2*t,class_n,only_on,only_off,mixed,n_valid,
  no_valid_window=class_n-n_valid)]
w[, `:=`(on_percent=100*only_on/class_n,off_percent=100*only_off/class_n,
  mixed_percent=100*mixed/class_n,no_valid_percent=100*no_valid_window/class_n)]
stopifnot(nrow(w)==216L,!anyDuplicated(w,by=c("database","class","window_start_h")),
  all(w$only_on+w$only_off+w$mixed+w$no_valid_window==w$class_n))
pub(w,"window_status_counts")

wb <- createWorkbook()
head_style <- createStyle(fontColour="#FFFFFF",fgFill="#1C3F59",textDecoration="bold",wrapText=TRUE)
number_style <- createStyle(numFmt="0.00")
add_sheet <- function(name,title,note,x,percent_cols) {
  addWorksheet(wb,name)
  writeData(wb,name,title,startRow=1)
  addStyle(wb,name,createStyle(fontSize=15,textDecoration="bold"),rows=1,cols=1)
  writeData(wb,name,note,startRow=2)
  mergeCells(wb,name,cols=1:ncol(x),rows=2)
  addStyle(wb,name,createStyle(wrapText=TRUE,fontColour="#4C5C69"),rows=2,cols=1)
  setRowHeights(wb,name,rows=2,heights=30)
  writeDataTable(wb,name,x,startRow=4,tableStyle="TableStyleLight9",withFilter=TRUE)
  addStyle(wb,name,head_style,rows=4,cols=seq_len(ncol(x)),gridExpand=TRUE,stack=TRUE)
  setRowHeights(wb,name,rows=4,heights=31)
  addStyle(wb,name,number_style,rows=seq_len(nrow(x))+4L,cols=percent_cols,gridExpand=TRUE)
  setColWidths(wb,name,cols=seq_len(ncol(x)),widths=c(16,14,rep(14,ncol(x)-2L)))
  freezePane(wb,name,firstActiveRow=5,firstActiveCol=3)
}
wide <- dcast(crude,database+class+n_cohort~outcome,
              value.var=c("n_known","deaths","mortality_percent"))
setorder(wide,database,class)
wide <- wide[order(match(database,unname(db_labels)),match(class,c("Overall",class_levels)))]
wide <- wide[,.(Database=database,Class=class,`Cohort N`=n_cohort,
  `ICU known N`=n_known_icu_death,`ICU deaths`=deaths_icu_death,`ICU mortality (%)`=mortality_percent_icu_death,
  `Hospital known N`=n_known_hospital_death,`Hospital deaths`=deaths_hospital_death,
  `Hospital mortality (%)`=mortality_percent_hospital_death)]
add_sheet("Crude mortality","Crude ICU and hospital mortality",
  "Each rate uses known outcomes within the full frozen-class cohort. HiRID hospital outcomes are unavailable.",
  wide,c(6,9))
win <- w[,.(Database=database,Class=class,`Tv window (h)`=sprintf("%d–%d",window_start_h,window_end_h),
  `Class N`=class_n,`On drug only`=only_on,`Off drug only`=only_off,Mixed=mixed,
  `Valid window`=n_valid,`No valid window`=no_valid_window,
  `On drug only (%)`=on_percent,`Off drug only (%)`=off_percent,
  `Mixed (%)`=mixed_percent,`No valid window (%)`=no_valid_percent)]
add_sheet("Window status","Vasopressor status in 12 two-hour windows",
  "Percentages use the full class size. Mixed means that the window contains at least one valid on-drug hour and one valid off-drug hour.",
  win,10:13)
book <- file.path(tbl,"Crude_mortality_and_window_status.xlsx")
saveWorkbook(wb,book,overwrite=TRUE)
stopifnot(identical(getSheetNames(book),c("Crude mortality","Window status")),
          nrow(read.xlsx(book,sheet=1,startRow=4))==21L,nrow(read.xlsx(book,sheet=2,startRow=4))==216L)

th_out <- theme_classic(base_family="Helvetica",base_size=14)+
  theme(text=element_text(colour="black"),plot.title=element_text(face="bold",hjust=.5,size=16),
  axis.text=element_text(colour="#333333"),axis.line=element_line(linewidth=.55),
  axis.ticks=element_line(linewidth=.5),legend.title=element_blank(),
  plot.margin=margin(12,16,12,12),plot.tag=element_text(face="bold",size=20),plot.tag.position=c(0,1))
legacy_icu <- fread(file.path(refresh,"eicu/landmark_cox_raw_925.csv"),
  select=c("patientunitstayid","icu_time_days","icu_death"))
legacy_hosp <- fread(file.path(refresh,"eicu/hospital_km_cohort.csv"),
  select=c("patientunitstayid","hosp_time_days","hospital_death"))
setnames(legacy_icu,c("patientunitstayid","icu_time_days","icu_death"),c("id","days","event"))
setnames(legacy_hosp,c("patientunitstayid","hosp_time_days","hospital_death"),c("id","days","event"))
stopifnot(nrow(legacy_icu)==925L,nrow(legacy_hosp)==896L,
  !anyDuplicated(legacy_icu$id),!anyDuplicated(legacy_hosp$id))
e_new <- raw[["eICU"]]
km_icu <- e_new[id %in% legacy_icu$id,.(id,class)]
km_hosp <- e_new[id %in% legacy_hosp$id,.(id,class)]
km_icu <- legacy_icu[km_icu,on="id"]
km_hosp <- legacy_hosp[km_hosp,on="id"]
stopifnot(setequal(e_new[landmark_in_icu==1,id],km_icu$id),
  all(km_icu$event==e_new$icu_death[match(km_icu$id,e_new$id)]),
  all(km_hosp$event==e_new$hospital_death[match(km_hosp$id,e_new$id)]))
risk_colors <- function(g) {
  if(inherits(g,"text")) {
    n <- as.character(g$label)
    matched <- n %in% class_levels
    if(any(matched)) {
      col <- rep(g$gp$col,length.out=length(n))
      col[matched] <- class_colors[n[matched]]
      g$gp$col <- col
    }
  }
  if(length(g$children)) for(j in seq_along(g$children)) g$children[[j]] <- risk_colors(g$children[[j]])
  if(length(g$grobs)) for(j in seq_along(g$grobs)) g$grobs[[j]] <- risk_colors(g$grobs[[j]])
  g
}
make_km <- function(x,endpoint,tag) {
  stopifnot(!anyNA(x),all(x$days>0),all(x$event %in% 0:1),setequal(x$class,class_levels))
  x[,class:=factor(class,levels=class_levels)]
  km <- survfit(Surv(days,event)~class,data=x)
  sm <- summary(km,censored=TRUE)
  curve <- data.table(class=sub("class=","",as.character(sm$strata)),
    time=sm$time,survival=sm$surv,n_risk=sm$n.risk,n_event=sm$n.event)
  lr <- survdiff(Surv(days,event)~class,data=x)
  p <- pchisq(lr$chisq,length(lr$n)-1L,lower.tail=FALSE)
  stat <- x[,.(n=.N,deaths=sum(event),cutoff=if(.N>=5L) min(30,sort(days,decreasing=TRUE)[5L]) else 0),
            by=class]
  shown <- rbindlist(lapply(class_levels,function(k) {
    end <- stat[class==k,cutoff]
    z <- curve[class==k & time<=end,.(class,time,survival)]
    last <- if(nrow(z)) tail(z$survival,1) else 1
    rbind(data.table(class=k,time=0,survival=1),z,data.table(class=k,time=end,survival=last))
  }))
  ticks <- seq(0,30,5)
  sr <- summary(km,times=ticks,extend=TRUE)
  risk <- data.table(class=sub("class=","",as.character(sr$strata)),time=sr$time,n_risk=sr$n.risk)
  stopifnot(all(risk$n_risk==vapply(seq_len(nrow(risk)),function(i)
    sum(x$class==risk$class[i]&x$days>=risk$time[i]),integer(1))))
  note <- if (p<.001) "Log-rank P<0.001" else sprintf("Log-rank P=%.3f",p)
  labels <- setNames(sprintf("%s (n=%s)",stat$class,stat$n),stat$class)
  pkm <- ggplot(shown,aes(time,survival,colour=class))+geom_step(linewidth=.85)+
    scale_colour_manual(values=class_colors,labels=labels)+
    scale_x_continuous(breaks=ticks,expand=expansion(mult=.045))+
    scale_y_continuous(breaks=seq(0,1,.2),expand=expansion(mult=.045))+
    coord_cartesian(xlim=c(0,30),ylim=c(0,1))+
    annotate("label",x=29.1,y=.97,label=note,hjust=1,size=3.5,
      label.padding=unit(.15,"lines"),linewidth=.3,fontface="italic")+
    labs(x="Days",y="Survival probability",title=paste("eICU-CRD:",endpoint,"Survival"),tag=tag)+th_out+
    theme(legend.position="inside",legend.position.inside=c(.02,.03),legend.justification=c(0,0),
      legend.background=element_rect(fill="white",colour=NA),legend.key.height=unit(.3,"cm"),
      legend.text=element_text(size=10),legend.margin=margin(3,3,3,3))
  prisk <- ggplot(risk,aes(time,factor(class,levels=rev(class_levels)),label=n_risk,colour=class))+
    geom_text(size=3.4)+scale_colour_manual(values=class_colors)+
    scale_x_continuous(breaks=ticks,limits=c(0,30),expand=expansion(mult=.045))+
    labs(x="Days",y=NULL,title="Number at risk")+th_out+
    theme(legend.position="none",axis.line.y=element_blank(),axis.ticks.y=element_blank(),
      plot.title=element_text(hjust=0,size=11),axis.text=element_text(size=10))
  gp <- ggplotGrob(pkm)
  gr <- ggplotGrob(prisk)
  ai <- which(gr$layout$name=="axis-l")
  gr$grobs[[ai]] <- risk_colors(gr$grobs[[ai]])
  widths <- unit.pmax(gp$widths,gr$widths)
  gp$widths <- gr$widths <- widths
  pub(curve,paste0("eICU_",endpoint,"_KM_curve"))
  pub(risk,paste0("eICU_",endpoint,"_number_at_risk"))
  pub(stat[, `:=`(logrank_p=p,total_n=nrow(x),total_deaths=sum(x$event))],
      paste0("eICU_",endpoint,"_KM_summary"))
  arrangeGrob(gp,gr,ncol=1,heights=c(4,1.4))
}
outcome_c <- make_km(km_icu,"ICU","C")
hospital_a <- make_km(km_hosp,"Hospital","A")

draw_bars <- function(d,overall,outcome_key,title,tag) {
  z <- copy(d[n_known>0])
  if(overall) {
    z <- z[class=="Overall"]
    z[, group:=factor(outcome,levels=names(endpoints))]
    ticks <- unname(endpoints)
    dx <- c(-.24,0,.24)
  } else {
    z <- z[class!="Overall" & outcome==outcome_key]
    z[,group:=factor(class,levels=class_levels)]
    ticks <- class_levels
    dx <- if(outcome_key=="icu_death") c(-.25,0,.25) else c(-.15,.15)
  }
  z[, `:=`(label=sprintf("%.1f%%",mortality_percent),db_index=match(database,names(db_colors)))]
  z[,x:=as.integer(group)+dx[db_index]]
  z[, c("label_x","label_y") := {
    lx <- x
    if(!overall && length(dx)==3L) {
      lx <- x+c(-.06,0,.06)[db_index]
      if(.N==3L) {
        left <- mortality_percent[db_index==1L]
        right <- mortality_percent[db_index==3L]
        lx[db_index==2L] <- x[db_index==2L]+if(left>right) .04 else -.04
      }
    }
    # Clear any adjacent bar under the label, then stagger labels that are close.
    ly <- if(overall) mortality_percent+1.05 else {
      vapply(seq_len(.N),function(j) max(mortality_percent[abs(x-lx[j])<.285])+1.05,numeric(1))
    }
    order_y <- order(ly,lx)
    if(!overall && .N>1L) for(j in 2:.N) {
      this <- order_y[j]
      below <- order_y[seq_len(j-1L)]
      nearby <- below[abs(lx[below]-lx[this])<.38]
      if(length(nearby)) ly[this] <- max(ly[this],max(ly[nearby])+2.8)
    }
    list(lx,ly)
  },by=group]
  top <- max(if(overall) 65 else 70,ceiling((max(z$label_y)+4)/10)*10)
  ggplot(z,aes(x,mortality_percent,fill=database))+
    geom_col(width=if(length(dx)==3L) .22 else .27)+
    geom_text(aes(x=label_x,y=label_y,label=label),vjust=0,size=if(overall) 4.3 else 3.3,colour="black")+
    scale_fill_manual(values=db_colors,breaks=intersect(names(db_colors),z$database))+
    scale_x_continuous(breaks=seq_along(ticks),labels=ticks,limits=c(.5,length(ticks)+.5))+
    scale_y_continuous(breaks=seq(0,top,10),limits=c(0,top),expand=expansion(mult=0))+
    labs(x=if(overall) NULL else "Trajectory class",y="Mortality (%)",title=title,tag=tag)+th_out+
    theme(legend.position="bottom",legend.direction="horizontal",legend.text=element_text(size=12),
      legend.key.width=unit(.65,"cm"),legend.key.height=unit(.4,"cm"),axis.title=element_text(size=14),
      axis.text.x=element_text(size=12,face=if(overall) "plain" else "bold"),
      panel.grid.major.y=element_line(colour="#EBEBEB",linewidth=.3))+
    guides(fill=guide_legend(nrow=1))
}
s8 <- arrangeGrob(hospital_a,
  draw_bars(crude,TRUE,NULL,"Overall mortality","B"),
  draw_bars(crude,FALSE,"icu_death","ICU mortality by trajectory class","C"),
  draw_bars(crude,FALSE,"hospital_death","Hospital mortality by trajectory class","D"),
  ncol=2,heights=c(1.1,1))
save_fig(s8,"Figure_S8_mortality_comparison",16,13)
hirid <- crude[database=="HiRID" & outcome=="icu_death" & class!="Overall"]
z <- qnorm(.975)
hirid[, rate:=deaths/n_known]
hirid[, `:=`(centre=(rate+z^2/(2*n_known))/(1+z^2/n_known),
  half=z*sqrt(rate*(1-rate)/n_known+z^2/(4*n_known^2))/(1+z^2/n_known))]
hirid[, `:=`(lo=100*(centre-half),hi=100*(centre+half),
  y=7-match(class,class_levels),label=sprintf("%d/%d (%.1f%%)",deaths,n_known,mortality_percent))]
lim <- max(50,ceiling(max(hirid$hi)/10)*10)
outcome_d <- ggplot(hirid,aes(y=y,colour=class))+
  geom_errorbar(aes(xmin=lo,xmax=hi),orientation="y",width=.17,linewidth=.85)+
  geom_point(aes(x=mortality_percent),size=3.4)+
  geom_text(aes(x=lim+2,label=label),hjust=0,colour="black",size=4.1)+
  annotate("text",x=lim+2,y=6.65,label="Deaths/N (%)",hjust=0,size=4.1,fontface="bold")+
  scale_colour_manual(values=class_colors)+
  scale_y_continuous(breaks=1:6,labels=rev(class_levels),expand=expansion(mult=0))+
  scale_x_continuous(breaks=seq(0,lim,10),expand=expansion(mult=.045))+
  coord_cartesian(xlim=c(0,lim),ylim=c(.5,6.9),clip="off")+
  labs(x="ICU mortality (%)",y=NULL,title="HiRID: ICU Mortality",tag="D")+th_out+
  theme(legend.position="none",axis.text.y=element_text(face="bold",size=14),plot.margin=margin(12,125,12,12))
pub(hirid,"HiRID_ICU_crude_mortality_Wilson")
cat("MORTALITY, WINDOW STATUS AND FIGURE S8 COMPLETE IN RSTUDIO\n")
