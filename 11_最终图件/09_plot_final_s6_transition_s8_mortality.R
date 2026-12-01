source("修改_1/V15图件P0修正_20261128/scripts/common.R")
library(patchwork)
archive <- file.path(old,"V8更新_表1_图S1_S2_S4_S7/audit")
tr <- fread(file.path(archive,"Figure_S7_transition_counts.csv"))
stopifnot(nrow(tr)==72L,!anyDuplicated(tr,by=c("database","frozen","recalibrated")),
          all(abs(tr[,sum(percent),by=.(database,frozen)]$V1-100)<1e-8))
tr[, `:=`(frozen_class=factor(paste0("C",frozen),levels=classes),
          recalibrated_class=factor(paste0("C",recalibrated),levels=classes),
          lab=sprintf("%d\n%.1f%%",N,percent))]
diagonal <- tr[frozen==recalibrated][order(match(database,c("eICU","HiRID")),frozen)]
stopifnot(identical(round(diagonal[frozen==2L,percent],1),c(72.2,79.9)),
          identical(round(diagonal[frozen==5L,percent],1),c(100,100)),
          identical(tr[frozen==6L,.(n=sum(N)),by=database][match(c("eICU","HiRID"),database)]$n,c(151L,486L)))
plot_transition <- function(d,label,legend=FALSE) {
  p <- ggplot(d,aes(recalibrated_class,frozen_class,fill=percent))+
    geom_tile(colour="white",linewidth=.18)+
    geom_text(aes(label=lab,colour=percent>55),size=3.18,lineheight=.95,show.legend=FALSE)+
    scale_colour_manual(values=c("FALSE"="#17212B","TRUE"="white"))+
    scale_fill_gradientn(colours=c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"),
                         limits=c(0,100),breaks=seq(0,100,20))+
    scale_x_discrete(breaks=classes,limits=classes,drop=FALSE,expand=expansion(mult=0))+
    scale_y_discrete(breaks=rev(classes),limits=rev(classes),drop=FALSE,expand=expansion(mult=0))+
    coord_fixed()+
    labs(title=sprintf("%s: agreement %.2f%%",label,d$agreement[1]),
         x="Recalibrated class",y="Frozen class",fill="Within frozen class (%)")+
    theme_classic(base_family="Helvetica",base_size=12)+
    theme(plot.title=element_text(hjust=.5,face="bold",size=14),
          axis.text=element_text(colour="#222222"),legend.position=if(legend) "right" else "none",
          legend.title=element_text(angle=90,hjust=.5),plot.margin=margin(4,8,8,8))+
    guides(fill=guide_colourbar(barheight=unit(3.3,"in"),barwidth=unit(.18,"in"),
                              theme=theme(legend.title.position="right")))
  built <- ggplot_build(p)
  stopifnot(identical(built$layout$panel_scales_x[[1]]$get_labels(),classes),
            identical(built$layout$panel_scales_y[[1]]$get_labels(),rev(classes)),
            all(as.integer(built$data[[1]]$x)==d$recalibrated),
            all(as.integer(built$data[[1]]$y)==7L-d$frozen))
  p
}
transition <- arrangeGrob(plot_transition(tr[database=="eICU"],"eICU-CRD"),
  plot_transition(tr[database=="HiRID"],"HiRID",TRUE),ncol=2,widths=c(1,1.22))
export(transition,"S06",12.2,5.4)
fwrite(diagonal,file.path(root,"audit/S06_diagonal_verified.csv"))

m <- fread(file.path(audit,"crude_mortality_full_cohorts.csv"))[n_known>0L]
k <- m[class=="Overall"]
stopifnot(k[database=="MIMIC-IV",all(n_known==4863L)],
          k[database=="eICU-CRD"&outcome=="icu_death",n_known]==609L,
          k[database=="eICU-CRD"&outcome=="hospital_death",n_known]==605L,
          k[database=="HiRID",n_known]==1842L)
palette <- c("MIMIC-IV"="#2166AC","eICU-CRD"="#E58632","HiRID"="#3C9B70")
m[, database:=factor(database,levels=names(palette))]
m[, `:=`(q=deaths/n_known,w=qnorm(.975)^2)]
m[, `:=`(centre=(q+w/(2*n_known))/(1+w/n_known),
          half=sqrt(w*(q*(1-q)/n_known+w/(4*n_known^2)))/(1+w/n_known))]
plot_mortality <- function(d,axis,title,tag,show=FALSE) {
  d[, group_label:=factor(get(axis),levels=if(axis=="class") classes else c("ICU mortality","Hospital mortality"))]
  dodge <- position_dodge(width=.82)
  ggplot(d,aes(group_label,q,fill=database,group=database))+
    geom_col(width=.73,position=dodge,show.legend=show)+
    geom_errorbar(aes(ymin=centre-half,ymax=centre+half),position=dodge,width=.15,linewidth=.4,show.legend=FALSE)+
    geom_text(aes(y=centre+half,label=sprintf("%.1f%%",100*q)),vjust=-.42,size=3.4,
              position=dodge,show.legend=FALSE)+
    scale_fill_manual(values=palette,limits=names(palette),drop=FALSE,name=NULL)+
    scale_y_continuous(labels=per,expand=expansion(mult=c(0,.18)))+
    labs(title=title,tag=tag,x=if(axis=="class") "Trajectory class" else NULL,y="Mortality")+
    theme_classic(base_size=13,base_family="Helvetica")+
    theme(plot.title=element_text(size=17,face="bold"),plot.tag=element_text(size=20,face="bold"),
          legend.position="bottom",axis.text.x=element_text(colour="black"))
}
fig <- plot_mortality(m[class=="Overall"],"endpoint","Overall mortality","A")/
  plot_mortality(m[class!="Overall"&outcome=="icu_death"],"class","ICU mortality by trajectory class","B",TRUE)/
  plot_mortality(m[class!="Overall"&outcome=="hospital_death"],"class","Hospital mortality by trajectory class","C")+
  plot_layout(guides="collect")+
  plot_annotation(title="Full trajectory cohorts with known outcomes",
      subtitle="MIMIC-IV: n = 4,863  |  eICU-CRD: n = 609 ICU / 605 hospital  |  HiRID: n = 1,842",
      caption="Error bars show Wilson 95% confidence intervals.",
      theme=theme(plot.title=element_text(face="bold",size=17),plot.subtitle=element_text(size=12)))
g <- patchworkGrob(fig & theme(legend.position="bottom"))
legend_box <- g$grobs[[which(g$layout$name=="guide-box")]]
stopifnot(sum(legend_box$layout$name=="guides")==1L)
legend_labels <- legend_box$grobs[[which(legend_box$layout$name=="guides")]]
stopifnot(sum(startsWith(legend_labels$layout$name,"label-"))==3L)
export(g,"S08",12,14.7)
