suppressPackageStartupMessages(library(lcmm))
class_n <- post[["MIMIC-IV"]][,.N,by=class][match(class_levels,class),N]
t <- seq(1,12,length.out=241)
set.seed(224226)
a <- as.data.table(predictY(fit,newdata=data.frame(z=(t-6.5)/5.5),
                           var.time="z",draws=TRUE,ndraws=10000)$pred)
p <- rbindlist(lapply(1:6,function(j) data.table(
  t=t,Class=factor(paste0("C",map[j]),levels=class_levels),
  fit=a[[sprintf("Ypred_class%d",j)]],lo=a[[sprintf("lower.Ypred_class%d",j)]],
  hi=a[[sprintf("upper.Ypred_class%d",j)]])))
p[, `:=`(hour=2*t-1,v=10^fit-.1,vl=10^lo-.1,vh=10^hi-.1)]
stopifnot(all(is.finite(p$vl)&p$vl>0&p$vl<=p$v&p$v<=p$vh))
obs <- coverage[database=="MIMIC-IV"]
stopifnot(all(abs(p[t %in% c(1,12),.(t,display=as.integer(Class),v)][
  obs[t %in% c(1,12)],on=.(t,display),v-fitted_mVNERi])<1e-8))
pub(p,"Figure_2_S2_predictions")
pub(obs,"Figure_S2_observed_windows")
labels_main <- setNames(sprintf("%s (n=%s)",class_levels,fmt(class_n)),class_levels)
labels_supp <- setNames(sprintf("%s (n=%s; %.1f%%)",class_levels,fmt(class_n),
                                100*class_n/sum(class_n)),class_levels)
th <- theme_classic(base_size=14,base_family="Helvetica")+
  theme(text=element_text(colour="black"),axis.text=element_text(colour="#333333"),
        axis.line=element_line(linewidth=.55),axis.ticks=element_line(linewidth=.5),
        legend.position="bottom",plot.margin=margin(12,16,12,12))
f2 <- ggplot(p,aes(t,v,colour=Class,fill=Class))+
  geom_ribbon(aes(ymin=vl,ymax=vh),alpha=.15,colour=NA)+geom_line(linewidth=1.2)+
  scale_colour_manual(values=class_colors,labels=labels_main)+
  scale_fill_manual(values=class_colors,labels=labels_main)+
  scale_x_continuous(breaks=1:12,labels=paste0(seq(0,22,2),"–",seq(2,24,2),"h"),
                     expand=expansion(mult=.025))+
  scale_y_log10(breaks=c(.5,1,2,5,10,20,50,100),labels=fmt,
                limits=c(NA,max(100,max(p$vh)*1.02)))+
  labs(title="mVNERi Trajectories (6–Class, MIMIC–IV)",x="Time (hours)",y="mVNERi",
       colour="Trajectory Class",fill="Trajectory Class")+
  guides(colour=guide_legend(nrow=1),fill=guide_legend(nrow=1))+th+
  theme(plot.title=element_text(hjust=0,size=23),axis.title=element_text(size=18),
        axis.text=element_text(size=14),axis.text.x=element_text(angle=45,hjust=1),
        legend.title=element_text(size=16),legend.text=element_text(size=14),
        legend.key.width=unit(.7,"cm"))
save_fig(f2,"Figure_2_trajectories_support",16,8.5)

sbase <- theme_classic(base_size=11,base_family="Helvetica")+
  theme(legend.position="bottom",plot.margin=margin(10,12,10,12))
scale_panel <- function(v,lo,hi,title,label,b) {
  ggplot(p,aes(hour,.data[[v]],colour=Class,fill=Class))+
    geom_ribbon(aes(ymin=.data[[lo]],ymax=.data[[hi]]),alpha=.12,colour=NA)+geom_line(linewidth=1)+
    scale_colour_manual(values=class_colors,labels=labels_supp)+
    scale_fill_manual(values=class_colors,labels=labels_supp)+
    scale_x_continuous(breaks=seq(1,23,2))+scale_y_continuous(breaks=b)+
    labs(x="Time (hours)",y=label,title=title,colour=NULL,fill=NULL)+
    guides(colour=guide_legend(nrow=2),fill=guide_legend(nrow=2))+sbase
}
obs[, `:=`(hour=2*t-1,label=factor(paste0("C",display),levels=rev(class_levels)))]
support <- ggplot(obs,aes(hour,label,fill=n_valid))+
  geom_tile(width=1.9,height=.9)+geom_text(aes(label=n_valid),size=3,colour="#172A3A")+
  scale_fill_gradient(low="#F3F6F9",high="#73A8C5")+
  scale_x_continuous(breaks=seq(1,23,2))+
  labs(x="Time (hours)",y=NULL,title="C  Number of observed windows")+sbase+
  theme(legend.position="none")
s2 <- arrangeGrob(scale_panel("v","vl","vh","A  Original scale","mVNERi",seq(0,100,20)),
  scale_panel("fit","lo","hi","B  Model scale",expression(log[10](mVNERi+0.1)),seq(0,2,.5)),
  support,ncol=1,heights=c(2,2,1.2))
save_fig(s2,"Figure_S2_trajectory_scales_and_support",13,15)

# Recount the 63 approved V8 characteristics in the exact new analysis cohorts.
spec <- fread(file.path(manuscript,"table_expansion_20261031/audit/table_variable_specification.csv"))[
  missingness_figure==TRUE & !variable %in% c("mvneri_first","valid_windows")]
data <- as.data.table(readRDS("数据和代码/table_expansion_20261031/private/table_analysis_data.rds"))
stopifnot(nrow(spec)==63L,all(spec$variable %in% names(data)))
dbs <- c("mimic","eicu","hirid")
colors <- setNames(unname(db_colors),dbs)
db_names <- c(mimic=db_labels[[1L]],eicu=db_labels[[2L]],hirid=db_labels[[3L]])
labels_s3 <- setNames(sprintf("%s (n = %s)", db_names,fmt(expected)),dbs)
n_post <- length(post)
counted <- rbindlist(lapply(seq_len(n_post),function(j) {
  db <- dbs[j]
  ids <- post[[j]]$id
  all_patients <- data[database==db]
  stopifnot(!anyDuplicated(all_patients$id),all(ids %in% all_patients$id))
  x <- all_patients[match(ids,id)]
  stopifnot(all(x$id==ids))
  rbindlist(lapply(seq_len(nrow(spec)),function(i) {
    v <- spec$variable[i]
    observed <- if(v %in% c("mvneri_min","mvneri_median")) {
      # Every included record has at least six newly observed on-drug windows.
      length(ids)
    } else sum(is.finite(x[[v]]))
    data.table(variable=v,group=db,n_total=length(ids),n_observed=observed,
      n_missing=length(ids)-observed,missing_percent=100*(length(ids)-observed)/length(ids),
      Characteristic=spec$label[i],Section=spec$section[i],row_order=i,
      unavailable=observed==0L,retained_in_Table1=spec$main[i])
  }))
}))
stopifnot(nrow(counted)==189L,counted[group=="eicu" & variable=="temp",n_missing]==0L)
display_spec <- spec
displayed <- copy(counted)
displayed[,group:=factor(group,levels=dbs)]
displayed[,y_center:=nrow(display_spec)+1-row_order]
displayed[,y:=y_center+c(.27,0,-.27)[as.integer(group)]]
displayed[,percent_label:=fifelse(unavailable,"Not available",
                         fifelse(missing_percent<.1,"<0.1%",sprintf("%.1f%%",missing_percent)))]
displayed[n_missing==0L,percent_label:="0%"]
# Use the V8 drawing code for the grouped missingness bars and the 40% line.
source_lines <- readLines(file.path(manuscript,"scripts/plot_supplement_S3.R"),warn=FALSE)
start <- grep("^  p <- ggplot",source_lines)
end <- grep("^  stopifnot\\(isTRUE\\(capabilities",source_lines)-1L
stopifnot(length(start)==1L,length(end)==1L,end>start)
plot_scope <- new.env(parent=environment())
plot_scope$db_labels <- labels_s3
eval(parse(text=source_lines[start:end]),envir=plot_scope)
pub(displayed[order(row_order,group)],"Figure_S3_displayed_missingness")
save_fig(plot_scope$p,"Figure_S3_missingness",13,25)
cat("FIGURES 2, S2 AND S3 COMPLETE IN RSTUDIO\n")
