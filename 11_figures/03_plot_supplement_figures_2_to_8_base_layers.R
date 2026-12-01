source("修改_1/V15图件更新_20261128/scripts/common.R")
library(patchwork)
ar <- file.path(old,"V8更新_表1_图S1_S2_S4_S7/audit")
th <- theme_classic(base_size=13,base_family="Helvetica")+
  theme(plot.title=element_text(size=17,face="bold"),plot.tag=element_text(size=20,face="bold"))
sel <- fread(file.path(ar,"Figure_S2_model_selection.csv"))
cls <- fread(file.path(ar,"Figure_S2_class_proportions.csv"))
calc <- block("Manuscript_results_20261029/scripts/plot_supplement_S1.R","  line_blue <-","  proportion_plot <-")
calc <- sub_all(calc,c("c(10000, 12500, 15000, 17500)"="pretty(sel$BIC,5)"))
idx <- grep("^  selection <- ",calc)
calc[idx] <- paste0(
  '  thresh <- data.frame(variable=factor(labels[c(1,3,4)],levels=labels), threshold=c(.85,.70,.05))\n',
  '  quality_plot <- quality_plot+geom_hline(data=thresh,aes(yintercept=threshold),inherit.aes=FALSE,',
  'colour="#6B4B3E",linetype="longdash",linewidth=.45)+geom_text(data=thresh,aes(x=2,y=threshold,',
  'label=sprintf("Threshold: %.2f",threshold)),inherit.aes=FALSE,hjust=0,vjust=-.5,size=3,colour="#6B4B3E")\n',
  trimws(calc[idx]))
eval(parse(text=calc))
export(selection,"S02_AB",12,6.4)

ph <- fread(file.path(v15,"results/Figure_S4_MIMIC_PH.csv"))[term %chin% c("trajectory_class","GLOBAL")]
ph <- ph[model!="Model1" | term=="GLOBAL"]
ph[, Endpoint:=factor(ifelse(outcome=="icu_death","ICU mortality","Hospital mortality"),levels=c("ICU mortality","Hospital mortality"))]
ph[, Term:=ifelse(term=="GLOBAL","Global","Trajectory class")]
q <- ggplot(ph,aes(model,p_value,colour=Term))+
  geom_hline(yintercept=.05,linetype=2,colour="grey40")+
  geom_point(data=ph[model=="Model1"],size=1.8)+
  geom_point(data=ph[model!="Model1"],position=position_jitter(width=.08,height=0,seed=201118L),size=1.7)+
  annotate("text",x=3.3,y=.05,label="p = 0.05",vjust=-.5,hjust=1,colour="#444444",size=3.4)+
  facet_wrap(~Endpoint)+scale_y_log10()+scale_colour_manual(values=c(Global="#D55E00","Trajectory class"="#0072B2"))+
  labs(title="Proportional hazards diagnostics in MIMIC-IV",x=NULL,y="Schoenfeld test p value",colour=NULL)+th+
  theme(legend.position="bottom",strip.background=element_rect(fill="#EEEEEE"))
export(q,"S04_B",11,5)

tx <- "修改_1/R1-M1_新版液体激素Cox"
forest <- function(d,title,color) {
  if ("class" %in% names(d)) setnames(d,"class","group")
  d[,y:=rev(seq_len(.N))]
  d[,label:=sprintf("%s (%s/%s)",gsub("+"," + ",group,fixed=TRUE),fmt(ICU_deaths),fmt(patients))]
  d[,ratio:=sprintf("%.2f (%.2f–%.2f)",HR,lower,upper)]
  lim <- range(c(.23,3.1,.89*d$lower,1.07*d$upper))
  pos <- lim[2]*1.10
  ggplot(d,aes(y=y))+
    geom_hline(yintercept=d$y,colour="#ECECEC",linewidth=.4)+
    geom_vline(xintercept=1,linetype=2,colour="#777777")+
    geom_errorbar(aes(xmin=lower,xmax=upper),orientation="y",width=.14,linewidth=.8,colour=color)+
    geom_point(aes(x=HR),size=3,colour=color)+
    geom_text(aes(x=pos,label=ratio),hjust=0,size=4)+
    annotate("text",x=pos,y=nrow(d)+.58,label="aHR (95% CI)",hjust=0,fontface="bold",size=3.8)+
    scale_y_continuous(breaks=d$y,labels=d$label)+
    scale_x_log10(breaks=c(.125,.25,.5,1,2,3,4))+
    coord_cartesian(xlim=lim,ylim=c(.55,nrow(d)+.7),clip="off")+
    labs(title=title,subtitle="ICU deaths / patients shown beside each group",
         x="Adjusted cause-specific hazard ratio",y=NULL)+th+
    theme(plot.margin=margin(11,126,11,14),axis.text.y=element_text(colour="black"),
          axis.ticks.y=element_blank(),axis.line.y=element_blank())
}
fluid_counts <- fread(file.path(tx,"results/fluid_counts.csv"))[,.(patients=sum(patients),ICU_deaths=sum(ICU_deaths)),by=.(group=class)]
steroid_counts <- fread(file.path(tx,"results/steroid_counts.csv"))
d <- fluid_counts[fread(file.path(tx,"results/fluid_effects.csv")),on="group"]
s <- steroid_counts[fread(file.path(tx,"results/steroid_effects.csv")),on="group"]
export(arrangeGrob(forest(d,"First 24-hour intravenous intake (≥4.4 L vs <4.4 L)","#26776A"),
  forest(s,"Intravenous corticosteroids","#285F82"),ncol=1,heights=c(1.6,1)),"S05_C",12,8.2)
wdir <- file.path(tx,"敏感性分析/02_液体体重标准化/results")
n <- fread(file.path(wdir,"Cox_group_counts.csv"))[,.(patients=sum(patients),ICU_deaths=sum(ICU_deaths)),by=class]
d <- n[fread(file.path(wdir,"Cox_effects.csv")),on="class"]
cut <- fread(file.path(wdir,"Logistic_RCS_minimum.csv"))$cutoff_ml_kg
export(forest(d,sprintf("Weight-normalized intravenous intake (≥%.1f vs <%.1f mL/kg)",cut,cut),"#26776A"),
       "S05_F",12,5.5)
hdir <- file.path(tx,"敏感性分析/04_氢化可的松/results")
n <- fread(file.path(hdir,"Hydrocortisone_Cox_counts.csv"))
d <- n[fread(file.path(hdir,"Hydrocortisone_Cox_effects.csv")),on="group"]
export(forest(d,"Intravenous hydrocortisone and ICU mortality","#285F82"),"S05_G",12,4.4)

external <- fread(file.path(ar,"Figure_S7_transition_counts.csv"))
class_levels <- classes
tmpl <- block(file.path(old,"scripts/V8_table1_supplement.R"),"  plots <- lapply","  save_fig(arrangeGrob(grobs=plots")
tmpl <- sub_all(tmpl,c('agreement %.2f%%",db,'='agreement %.2f%%",if(db=="eICU") "eICU-CRD" else db,'))
eval(parse(text=tmpl))
export(arrangeGrob(grobs=plots,ncol=2,widths=c(1,1.23)),"S06",12.2,5.4)

raw <- fread(file.path(audit,"crude_mortality_full_cohorts.csv"))[n_known>0L]
db_palette <- c("MIMIC-IV"="#2166AC","eICU-CRD"="#E58632","HiRID"="#3C9B70")
raw[, database:=factor(database,levels=names(db_palette))]
raw[, `:=`(q=deaths/n_known,w=1.959964^2)]
raw[, `:=`(centre=(q+w/(2*n_known))/(1+w/n_known), half=sqrt(w*(q*(1-q)/n_known+w/(4*n_known^2)))/(1+w/n_known))]
cr <- function(d,axis,title,tag) {
  d[,grouping:=factor(get(axis),levels=if(axis=="class") classes else c("ICU mortality","Hospital mortality"))]
  dodge <- position_dodge(width=.82)
  ggplot(d,aes(grouping,q,fill=database,group=database))+
    geom_col(width=.73,position=dodge)+
    geom_errorbar(aes(ymin=centre-half,ymax=centre+half),position=dodge,width=.15,linewidth=.4)+
    geom_text(aes(y=centre+half,label=sprintf("%.1f%%",100*q)),vjust=-.42,size=3.4,position=dodge)+
    scale_fill_manual(values=db_palette,name=NULL)+scale_y_continuous(labels=per,expand=expansion(mult=c(0,.18)))+
    labs(title=title,tag=tag,x=if(axis=="class") "Trajectory class" else NULL,y="Mortality")+
    th+theme(legend.position="bottom",axis.text.x=element_text(colour="black"))
}
export(cr(raw[class=="Overall"],"endpoint","Overall mortality","A")/
  cr(raw[class!="Overall"&outcome=="icu_death"],"class","ICU mortality by trajectory class","B")/
  cr(raw[class!="Overall"&outcome=="hospital_death"],"class","Hospital mortality by trajectory class","C")+
  plot_layout(guides="collect") + plot_annotation(caption="Error bars show Wilson 95% confidence intervals.") &
  theme(legend.position="bottom"),"S08",12,14)
