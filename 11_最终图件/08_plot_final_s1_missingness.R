source("修改_1/V15图件P0修正_20261128/scripts/common.R")
db <- c(mimic="MIMIC-IV",eicu="eICU-CRD",hirid="HiRID")
avail <- "#BEDFC5"
db_color <- c("#2166AC","#E58632","#3C9B70")
s1 <- fread(file.path(v15,"results/Figure_S1_missingness.csv"))
s1[, cohort:=paste0(db[group]," (n = ",fmt(n_total),")")]
pro <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128/private"
inp <- lapply(c("MIMIC","eICU","HiRID"),function(n) readRDS(file.path(pro,paste0("prepared_",n,".rds")))$raw)
ln <- c(sofa_non_cv="Baseline non-cardiovascular SOFA",baseline_lactate="Baseline lactate (prognostic models)",
        map_mmhg="Baseline MAP",fluid_balance_ml="Pre-Tv 24-h fluid balance",age="Age",gender="Sex",charlson="Charlson comorbidity index",infection_site="Infection site")
pvars <- names(ln)
p <- rbindlist(lapply(seq_along(inp),function(j) {
  d <- inp[[j]]
  rbindlist(lapply(seq_along(pvars),function(i) {
    v <- pvars[i]
    used <- v != "infection_site" || j == 2L
    available <- used && v %in% names(d)
    gone <- if(available) sum(is.na(d[[v]])) else NA_integer_
    data.table(variable=v,Characteristic=unname(ln[v]),cohort=paste0(db[j]," (n = ",fmt(nrow(d)),")"),
               n_total=nrow(d),row_order=i,unavailable=used && !available,excluded_from_panel_model=!used,n_missing=gone,
               missing_percent=100*gone/nrow(d))
  }))
}))
stopifnot(p[variable=="infection_site" & grepl("^eICU-CRD",cohort),n_missing]==0L,
          all(p[variable=="infection_site" & !grepl("^eICU-CRD",cohort),excluded_from_panel_model]))
tvars <- c("Age","Sex","Baseline full SOFA","Baseline lactate (Tv ± 6 h)",
           "Charlson comorbidity index","First-24-h renal replacement therapy")
tx <- fread("修改_1/R1-M1_新版液体激素Cox/results/imputation_summary.csv")
t <- rbindlist(lapply(seq_len(nrow(tx)),function(i) {
  z <- tx[i]; missing <- c(0L,0L,z$sofa_missing,z$lactate_missing,0L,0L)
  data.table(Characteristic=tvars,row_order=seq_along(tvars),unavailable=FALSE,
      n_total=z$n,cohort=sprintf("%s (n = %s)",if(z$analysis=="fluid") "Fluids" else "Corticosteroids",fmt(z$n)),
      n_missing=missing,missing_percent=100*missing/z$n)
}))
fwrite(p,file.path(root,"audit/S01_prognostic_missingness.csv"))
fwrite(t,file.path(root,"audit/S01_treatment_missingness.csv"))
missing_panel <- function(d,title,palette,threshold=FALSE,caption=NULL) {
  d <- copy(d)
  if (!"excluded_from_panel_model" %in% names(d)) d[, excluded_from_panel_model:=FALSE]
  cohort_labels <- unique(d$cohort)
  key <- unique(d[,.(row_order,Characteristic)])[order(row_order)]
  d[, `:=`(centre=nrow(key)+1L-row_order,
           cohort_index=match(cohort,cohort_labels))]
  slots <- if (length(cohort_labels)==3L) c(113,129,145) else c(121,145)
  header <- data.table(x=slots,title=sub(" \\(n = .*$","",cohort_labels))
  d[, `:=`(y=centre+seq(.29,-.29,length.out=length(cohort_labels))[cohort_index],
           side_x=slots[cohort_index],
           note=fcase(excluded_from_panel_model,"—",
                unavailable,"Not available",
                missing_percent==0,"0%",
                missing_percent<.1,sprintf("%.2f%%",missing_percent),
                default=sprintf("%.1f%%",missing_percent)))]
  stopifnot(!anyNA(d$note),!anyDuplicated(d,by=c("centre","side_x")))
  ggplot(d)+
    geom_hline(yintercept=seq(1.5,nrow(key)-.5,1),colour="#ECEFF1",linewidth=.22)+
    {if(threshold) geom_vline(xintercept=40,linetype=2,colour="#C54239",linewidth=.45)}+
    geom_vline(xintercept=101.8,colour="#C8CBCE",linewidth=.42)+
    geom_rect(data=d[!unavailable & !excluded_from_panel_model & missing_percent>0],
              aes(xmin=0,xmax=missing_percent,ymin=y-.11,ymax=y+.11,fill=cohort))+
    geom_rect(data=d[unavailable==TRUE],aes(xmin=side_x-7.35,xmax=side_x+7.35,
                  ymin=centre-.34,ymax=centre+.34,fill="Not available"))+
    geom_text(aes(x=side_x,y=centre,label=note),size=2.9,colour="#263139")+
    geom_text(data=header,aes(x=x,y=nrow(key)+.79,label=title),
              fontface="bold",size=3.25,colour="#263139")+
    scale_fill_manual(values=c(setNames(palette,cohort_labels),"Not available"=avail),
      limits=c(cohort_labels,if(any(d$unavailable)) "Not available"),name=NULL,drop=FALSE)+
    scale_y_continuous(breaks=rev(seq_len(nrow(key))),labels=key$Characteristic,
                       expand=expansion(add=c(.6,.4)))+
    scale_x_continuous(limits=c(0,154),breaks=seq(0,100,20),expand=expansion(mult=0))+
    labs(title=title,x="Missing observations (%)",y=NULL,caption=caption)+
    theme_classic(base_family="Helvetica",base_size=12)+
    guides(fill=guide_legend(nrow=1))+
    theme(legend.position="top",legend.key.width=unit(.42,"cm"),
          plot.title=element_text(face="bold",hjust=0),axis.ticks.y=element_blank(),
          axis.text.y=element_text(colour="#262626"),plot.margin=margin(8,12,10,12),
          plot.caption=element_text(hjust=0,size=9),
          axis.line.x=element_blank())
}
a <- missing_panel(s1,"Missingness in the full trajectory cohorts",db_color,TRUE)
b <- missing_panel(p,"Prognostic-model covariates before imputation",db_color,
    caption="— indicates that the covariate is outside the cohort’s prognostic model.")
c <- missing_panel(t,"Treatment-model covariates before imputation (MIMIC-IV)",db_color[1:2])
plots <- lapply(list(a,b,c),ggplotGrob)
aligned <- Reduce(unit.pmax,lapply(plots,function(g) g$widths))
plots <- lapply(plots,function(g) {g$widths <- aligned; g})
export(arrangeGrob(grobs=plots,ncol=1,heights=c(25,5,4.5)),"S01",15.4,34.5)
