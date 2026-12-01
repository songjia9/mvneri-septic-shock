local({
  source("修改_1/V15图件更新_20261128/scripts/common.R", local=TRUE)
  suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
  d <- "修改_1/V15_地标联动核查_20261128"
  release <- stage
  codes <- c("arterial","c005")
  classes <- paste0("C",1:6)
  colors <- setNames(c("#123F83","#E31C19","#39AA39","#258EAC","#875A92","#F2A48D"),classes)
  ids <- c("minimum","winsor99","long24","classic_vneri","early48","posterior_ge_08","ge10","kotani7","v8_frozen",codes)
  names_en <- setNames(c("Window minimum","Hourly P99 winsorization","Long course (>24h)","Classic VNERi",
                       "Shock present by ICU +48h","Main-model posterior >=0.8","At least 10 valid on-drug windows",
                       "Kotani seven-drug adaptation","Whole-hour unregularized NEE",
                       "Arterial DAP only","Regularization constant = 0.005"),ids)
  display <- setNames(seq_along(ids),ids)
  fmt <- function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
  general <- theme_classic(base_size=13,base_family="Helvetica")+
    theme(plot.title=element_text(face="bold",size=21,margin=margin(b=12)),
          strip.background=element_rect(fill="#EEF1F4",colour=NA),
          strip.text=element_text(size=12,margin=margin(7,2,7,2)),
          panel.spacing=unit(1.25,"lines"),axis.text=element_text(colour="black"),
          plot.margin=margin(12,15,12,12))
  or <- fread(file.path(d,"results/sensitivity_class_effects.csv"))[kind=="logistic" & analysis!="strict40"]
  model_order <- c("main","classic_vneri","early48","posterior_ge_08","ge10","kotani7","v8_frozen",codes,"posterior_weighted")
  model_labels <- c(main="Main model",names_en,posterior_weighted="Posterior weighting")
  for(e in c("icu_death","hosp_death")){
    x <- or[outcome==e]
    y <- x[,.(n=unique(n)),by=analysis][match(model_order,analysis)]
    number <- setNames(c(seq_along(ids),12L),c(ids,"posterior_weighted"))
    prefix <- ifelse(y$analysis=="main","",paste0("SA-",number[y$analysis],"  "))
    ylab <- setNames(paste0(prefix,model_labels[y$analysis]," (n = ",fmt(y$n),")"),y$analysis)
    x[,analysis:=factor(analysis,levels=rev(model_order))]
    x[,class:=factor(class,levels=classes[classes!="C4"])]
    dodge <- position_dodge(width=.62)
    ep <- if(e=="icu_death") "ICU mortality" else "Hospital mortality"
    g <- ggplot(x,aes(ratio,analysis,colour=class,shape=model,group=model))+
      geom_vline(xintercept=1,linetype=2,colour="#8A8A8A")+
      geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation="y",width=.16,linewidth=.55,position=dodge)+
      geom_point(size=2.2,position=dodge)+facet_grid(.~class)+
      scale_x_log10(breaks=c(.0625,.125,.25,.5,1,2,4,8),labels=as.character)+
      scale_y_discrete(labels=ylab)+scale_colour_manual(values=colors,guide="none")+
      scale_shape_manual(values=c(Model1=1,Model2=17,Model3=15),labels=c("Model 1","Model 2","Model 3"),name=NULL)+
      labs(title=paste0(ep,": three-model sensitivity analysis (Reference: C4)"),
           x="Odds ratio (log scale)",y=NULL)+general+theme(legend.position="bottom")
    file <- if(e=="icu_death") "S09_G.png" else "S09_H.png"
    ggsave(file.path(release,"supp_figures",file),g,width=18,height=11.5,dpi=100,
           device=ragg::agg_png,bg="white")
  }
  cat("V15 Figure S9G–H exported\n")
})
