local({
  source("修改_1/V15图件更新_20261128/scripts/common.R", local=TRUE)
  suppressPackageStartupMessages({library(data.table);library(ggplot2);library(grid);library(gridExtra)})
  out <- "/path/to/VNERi/修改_1/R1-M2_新版十项敏感性分析"
  source_dir <- "/tmp/vneri-two-sensitivity.n8hcV7"
  sens <- readRDS(file.path(source_dir,"summary.rds"))
  pr <- readRDS(file.path(source_dir,"prognosis.rds"))
  codes <- c("arterial","c005")
  stopifnot(identical(names(sens$analyses),codes),
            identical(sens$flow$analysis,codes),
            all(sens$flow$trajectory==c(2538L,4863L)),all(sens$flow$landmark==c(2401L,4540L)))
  append_for <- function(field) rbindlist(lapply(sens$analyses,`[[`,field),idcol="analysis")
  summaries <- rbindlist(lapply(sens$analyses,`[[`,"quality"))
  summaries[,min_class_percent:=100*min_proportion]
  trans <- append_for("transitions")
  setnames(trans,c("primary","refit"),c("primary_class","sensitivity_class"))
  gross <- rbindlist(lapply(sens$analyses,`[[`,"mortality"))
  gross <- gross[analysis %chin% codes & population=="trajectory"]
  gross[, `:=`(icu_mortality=ICU/n,hospital_mortality=Hospital/n,population="all_trajectory")]
  adj <- copy(pr$results[kind=="logistic"])
  stopifnot(
    identical(trans[,.(n=sum(n)),keyby=analysis]$n,as.integer(sens$flow$trajectory)),
    identical(gross[,.(n=sum(n)),keyby=analysis]$n,as.integer(sens$flow$trajectory)),
    nrow(adj)==60L,all(adj$class %chin% c("C1","C2","C3","C5","C6")),
    !anyDuplicated(adj,by=c("analysis","outcome","model","class")),
    identical(adj[,.(n=unique(n)),keyby=analysis]$n,as.integer(sens$flow$landmark)),
    all(adj$conf_low<adj$ratio & adj$ratio<adj$conf_high))
  add <- list(analysis_populations=copy(sens$flow),Table_S21_classification_summary=summaries,
              trajectory_predictions_95CI=append_for("curves"),classification_transitions=trans,
              mortality_by_class_population=gross,models123_class_effects_C4=adj)
  fields <- list(
    analysis_populations=c("analysis","source","trajectory","landmark","windows"),
    Table_S21_classification_summary=c("analysis","APPA","entropy","min_MPCMP","min_OCC","min_class_percent"),
    trajectory_predictions_95CI=c("analysis","class","t","fit","lower","upper"),
    classification_transitions=c("analysis","primary_class","sensitivity_class","n"),
    mortality_by_class_population=c("analysis","class","n","icu_mortality","hospital_mortality","population"),
    models123_class_effects_C4=c("analysis","class","outcome","kind","model","n","ratio","conf_low","conf_high"))
  read <- function(name) {
    old <- fread(file.path(out,"results",paste0(name,".csv")))
    use <- fields[[name]]
    newer <- add[[name]]
    stopifnot(!any(old$analysis%chin%codes),all(use %chin% names(newer)),all(use %chin% names(old)))
    if (name=="models123_class_effects_C4") old <- old[kind=="logistic"]
    rbindlist(list(old[,..use],newer[,..use]),use.names=TRUE)
  }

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
  save <- function(p,id,w,h){
    lookup <- c("01"="A","02"="B","03"="C","04"="D","05"="E","06"="F","07"="G","08"="H")
    part <- substr(id,12,13)
    stopifnot(part %in% names(lookup))
    if (part %in% c("01","02","03","05","06")) export(p,paste0("S09_",lookup[[part]]),w,h)
    id
  }

  p <- read("analysis_populations")[match(ids,analysis)]
  panel_key <- paste0(display,". ",names_en)
  names(panel_key) <- ids
  d <- melt(p,id.vars="analysis",measure.vars=c("source","trajectory","landmark"),
            variable.name="stage",value.name="patients")
  d[,stage:=factor(stage,levels=c("source","trajectory","landmark"),labels=c("Source","Trajectory","Landmark"))]
  d[,panel:=factor(panel_key[analysis],levels=panel_key)]
  p1 <- ggplot(d,aes(stage,patients,fill=stage))+
    geom_col(width=.63)+geom_text(aes(label=fmt(patients)),vjust=-.4,size=4.2)+
    facet_wrap(~panel,ncol=3,axes="all_x",axis.labels="all_x")+
    scale_fill_manual(values=c(Source="#D2D9DF",Trajectory="#277E92",Landmark="#173F6B"),guide="none")+
    scale_y_continuous(limits=c(0,5500),breaks=c(0,2000,4000),labels=fmt,expand=expansion(mult=0))+
    labs(title="Analysis populations",x=NULL,y="Patients")+general
  pdfs <- save(p1,"Figure_S09_01_analysis_populations",16,14.4)

  tc <- read("trajectory_predictions_95CI")
  panels <- setNames(paste0(names_en[ids],"\nn = ",fmt(p$trajectory)),ids)
  ref <- tc[analysis=="main",.(class,t,fit)]
  ref <- rbindlist(lapply(ids,function(a)copy(ref)[,panel:=factor(panels[a],levels=panels)]))
  curves <- tc[analysis%in%ids]
  curves[,panel:=factor(panels[analysis],levels=panels)]
  p2 <- ggplot(curves,aes(2*t-1,fit,colour=class,fill=class))+
    geom_line(data=ref,mapping=aes(x=2*t-1,y=fit,group=class,linetype="Primary model"),inherit.aes=FALSE,
              colour="grey55",linewidth=.52)+
    geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.12,colour=NA)+geom_line(linewidth=.8)+
    facet_wrap(~panel,ncol=2,scales="free_y")+
    scale_colour_manual(values=colors,name="Trajectory class",guide=guide_legend(nrow=1))+
    scale_fill_manual(values=colors,guide="none")+
    scale_linetype_manual(values=c("Primary model"="dashed"),name=NULL)+
    scale_x_continuous(breaks=c(1,6,12,18,23))+
    labs(title="Six-class sensitivity trajectories",x="Time (hours)",
         y="log10(index + 0.1)")+
    general+theme(legend.position="bottom")
  pdfs <- c(pdfs,save(p2,"Figure_S09_02_sensitivity_trajectories",13,20.9))

  q <- read("Table_S21_classification_summary")[match(c("main",ids),analysis)]
  q[,x:=seq_len(.N)]
  short_names <- c("Main\nmodel","Minimum","P99","Long\ncourse","Classic\nVNERi","Shock\n<=48h",
                    "Posterior\n>=0.8",">=10\non-drug","Kotani","Whole-hour\nNEE","Arterial\nDAP only","Constant\n0.005")
  met <- c("APPA","entropy","min_MPCMP","min_OCC","min_class_percent")
  qs <- c(.85,NA,.70,NA,5)
  titles <- c("APPA","Entropy","Minimum MPCMP","Minimum OCC","Minimum class proportion (%)")
  quality_theme <- theme_bw(base_size=12,base_family="Helvetica")+
    theme(panel.grid.major=element_line(colour="#E9E9E9",linewidth=.45),panel.grid.minor=element_blank(),
          panel.border=element_rect(colour="#292929",linewidth=.65),
          axis.text.x=element_text(size=9,lineheight=1.05),plot.title=element_text(face="bold",size=16,margin=margin(b=12)),
          plot.title.position="plot",plot.margin=margin(10,12,10,10))
  quality <- lapply(seq_along(met),function(i){
    z <- ggplot(q,aes(x,.data[[met[i]]]))+
      geom_point(colour="#2C3E50",size=2.8)+
      geom_point(data=q[analysis=="main"],shape=21,fill=NA,colour="#E94D35",size=5.8,stroke=1.3)+
      scale_x_continuous(breaks=q$x,labels=short_names,expand=expansion(mult=c(.04,.06)))+
      scale_y_continuous(expand=expansion(mult=c(.12,.13)))+labs(title=titles[i],x=NULL,y=NULL)+quality_theme
    if(is.finite(qs[i])) z <- z+geom_hline(yintercept=qs[i],colour="#E94D35",linetype=2,linewidth=.6)
    z
  })
  p3 <- arrangeGrob(arrangeGrob(grobs=quality[1:3],ncol=3),arrangeGrob(grobs=quality[4:5],ncol=2),
                    ncol=1,top=textGrob("Classification quality across sensitivity analyses",x=.015,hjust=0,
                                      gp=gpar(fontfamily="Helvetica",fontface="bold",fontsize=21)))
  pdfs <- c(pdfs,save(p3,"Figure_S09_03_classification_quality",21.6,10.5))

  d <- read("classification_transitions")
  d[,frac:=if(sum(n)>0) n/sum(n) else 0,by=.(analysis,primary_class)]
  d[,panel:=factor(names_en[analysis],levels=names_en)]
  d[,primary_class:=factor(primary_class,levels=rev(classes))]
  d[,ink:=ifelse(frac>.55,"white","#242424")]
  p4 <- ggplot(d,aes(sensitivity_class,primary_class,fill=frac))+
    geom_tile(colour="white",linewidth=.3)+
    geom_text(aes(label=paste0(n,"\n",sprintf("%.1f%%",100*frac)),colour=ink),size=2.85,lineheight=.9)+
    facet_wrap(~panel,ncol=3)+coord_equal()+scale_colour_identity()+
    scale_fill_gradient(low="#F2F6F8",high="#155D78",limits=c(0,1),labels=scales::label_percent(),name="Row %")+
    labs(title="Class correspondence in shared patients",x="Sensitivity class",y="Frozen main class")+
    general+theme(legend.position="bottom")
  pdfs <- c(pdfs,save(p4,"Figure_S09_04_class_transitions",14,15.7))

  death <- read("mortality_by_class_population")
  death[,select:=ifelse(analysis%in%c("early48","posterior_ge_08"),"landmark","all_trajectory")]
  death <- death[analysis%in%ids & population==select]
  source <- ifelse(p$analysis%in%c("early48","posterior_ge_08"),"Landmark","All trajectory patients")
  dlab <- setNames(paste0(panel_key[ids],"\n",source," (n = ",fmt(p$trajectory),")"),ids)
  death[,panel:=factor(dlab[analysis],levels=dlab)]
  death[,plot_x:=factor(paste(analysis,class,sep=":"),levels=unlist(lapply(ids,function(a)paste(a,classes,sep=":"))))]
  full_axis <- setNames(paste0(death$class,"\nn = ",fmt(death$n)),as.character(death$plot_x))
  endpoints <- c(icu="ICU",hospital="Hospital")
  for(e in names(endpoints)){
    field <- paste0(e,"_mortality")
    top <- min(1,ceiling((max(death[[field]])+.14)*10)/10)
    x <- ggplot(death,aes(plot_x,.data[[field]],fill=class))+
      geom_col(width=.70)+geom_text(aes(label=sprintf("%d/%d
(%.1f%%)",as.integer(round(n*.data[[field]])),n,100*.data[[field]])),vjust=-.27,size=3.15)+
      facet_wrap(~panel,ncol=3,scales="free_x",axes="all_x",axis.labels="all_x")+
      scale_x_discrete(labels=full_axis,expand=expansion(add=.65))+
      scale_y_continuous(limits=c(0,top),breaks=seq(0,top,.1),labels=scales::label_percent(),expand=expansion(mult=0))+
      scale_fill_manual(values=colors,guide="none")+
      labs(title=paste(endpoints[e],"mortality by sensitivity analysis and trajectory class"),x=NULL,y="Mortality (%)")+
      general+theme(axis.text.x=element_text(size=10,lineheight=1.2))
    pdfs <- c(pdfs,save(x,paste0("Figure_S09_0",length(pdfs)+1,"_",e,"_mortality"),17,15.7))
  }

})
