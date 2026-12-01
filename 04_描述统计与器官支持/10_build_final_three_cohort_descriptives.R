local({
  scripts <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/scripts"
  sys.source(file.path(scripts,"setup.R"),envir=environment())
  suppressPackageStartupMessages(library(lcmm))
  release <- file.path(out,"V8更新_表1_图S1_S2_S4_S7")
  fig <- release
  audit <- file.path(release,"audit")
  dir.create(audit,recursive=TRUE,showWarnings=FALSE)
  read_block <- function(path, start, end) {
    code <- readLines(path)
    first <- grep(start,code)
    last <- grep(end,code)
    stopifnot(length(first)==1L,length(last)==1L,first<last)
    code[seq.int(first,last-1L)]
  }
  tabsrc <- "数据和代码/table_expansion_20261031"
  original <- as.data.table(readRDS(file.path(tabsrc,"private/table_analysis_data.rds")))
  spec <- fread(file.path(manuscript,"table_expansion_20261031/audit/table_variable_specification.csv"))
  label_file <- fread(file.path(audit,"Table1_V8_row_map.csv"))
  stopifnot(!anyDuplicated(label_file$variable), all(label_file$variable %in% spec$variable))
  spec[label_file,on="variable",label:=i.Characteristic]
  hourly_parent <- "修改_1/R1-M2_mVNERi三库重算/private"
  hourly_paths <- setNames(file.path(hourly_parent,paste0(db_keys,"_hourly.csv")),db_keys)
  hourly_paths["eICU"] <- "修改_1/R1-M2_eICU_120分钟前值延续/private/eICU_hourly.csv"
  dbs <- c("mimic","eicu","hirid")
  minimum <- function(x) if(any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
  median_finite <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
  full <- rbindlist(Map(function(db,db_short) {
    p <- post[[db]]
    x <- original[database==db_short][match(p$id,id)]
    stopifnot(identical(as.character(x$id),as.character(p$id)))
    x[,trajectory:=p$class]
    w <- fread(file.path(model_root,"private",paste0(db,"_LCMM_input.csv")))
    stopifnot(setequal(w$id,p$id),all(is.finite(w$value)),!anyDuplicated(w,by=c("id","t")))
    w <- w[,.(mvneri_first=if(any(t==1)) value[t==1] else NA_real_,
      mvneri_median=median(value),valid_windows=.N),by=id]
    h <- fread(hourly_paths[[db]],select=c("id","hour","nee_on","nee_eff","mVNERi"))[id %in% p$id]
    stopifnot(setequal(h$id,p$id),!anyDuplicated(h,by=c("id","hour")),all(h$hour %in% 0:23))
    h <- h[,.(mvneri_min=minimum(mVNERi),
      nee_median=median_finite(fcoalesce(nee_on,nee_eff))),by=id]
    x[w,on="id",`:=`(mvneri_first=i.mvneri_first,mvneri_median=i.mvneri_median,valid_windows=i.valid_windows)]
    x[h,on="id",`:=`(mvneri_min=i.mvneri_min,nee_median=i.nee_median)]
    stopifnot(all(x$valid_windows>=6L & x$valid_windows<=12L),
              all(x$mvneri_min<=x$mvneri_median),all(is.finite(x$nee_median)))
    x
  },db_keys,dbs))
  counts <- full[,.(n=.N,icu_known=sum(!is.na(icu_death)),icu_deaths=sum(icu_death,na.rm=TRUE),
    hospital_known=sum(!is.na(hosp_death)),hospital_deaths=sum(hosp_death,na.rm=TRUE),
    valid_windows=sum(valid_windows)),by=database]
  stopifnot(all(counts$n==unname(expected)),all(counts$valid_windows==c(54132L,6024L,20711L)),
            all(counts$icu_deaths==c(1363L,186L,349L)),
            all(counts$hospital_known==c(4863L,605L,0L)),
            all(counts$hospital_deaths==c(1616L,239L,0L)))
  pub(counts,"Table1_cohort_checks")
  eval(parse(text=read_block(file.path(tabsrc,"scripts/08_tables_RStudio.R"),"^fmtp<-","^t1<-")),environment())
  shown <- spec[match(label_file$variable,variable)]
  stopifnot(nrow(shown)==58L,all(shown$main))
  t1 <- maketable(full,"database",dbs,"Table 1",shown)
  stopifnot(nrow(t1)==nrow(shown),identical(t1$Characteristic,label_file$Characteristic))
  t1 <- cbind(label_file[,.(variable)],t1)
  for(db in dbs) set(t1,j=db,value=ifelse(t1[[db]]=="Not available","—",t1[[db]]))
  fwrite(t1,file.path(release,"Table_1_cohort_characteristics.csv"),bom=TRUE)
  pub(rbindlist(tests),"Table1_tests")
  pub(rbindlist(pairout),"Table1_SMD_pairs")

  display_spec <- spec[missingness_figure==TRUE & !variable %in% c("mvneri_first","valid_windows")]
  displayed <- rbindlist(lapply(seq_len(nrow(display_spec)),function(i) {
    v <- display_spec$variable[i]
    rbindlist(lapply(dbs,function(db) {
      values <- full[database==db][[v]]
      n <- length(values)
      observed <- sum(is.finite(values))
      data.table(variable=v,Characteristic=display_spec$label[i],group=db,n_total=n,
        n_observed=observed,n_missing=n-observed,missing_percent=100*(n-observed)/n,
        unavailable=observed==0L,row_order=i,retained_in_Table1=v %in% shown$variable)
    }))
  }))
  stopifnot(nrow(display_spec)==63L,nrow(displayed)==189L,
            displayed[variable=="temp" & group=="eicu",n_missing]==0L)
  displayed[,group:=factor(group,levels=dbs)]
  displayed[,y:=nrow(display_spec)+1-row_order+c(.27,0,-.27)[as.integer(group)]]
  displayed[,percent_label:=ifelse(missing_percent<.1,"<0.1%",sprintf("%.1f%%",missing_percent))]
  displayed[n_missing==0L,percent_label:="0%"]
  displayed[unavailable==TRUE,percent_label:="Not available"]
  colors <- setNames(unname(db_colors),dbs)
  db_labels <- setNames(paste0(unname(db_labels)," (n = ",fmt(expected),")"),dbs)
  eval(parse(text=read_block(file.path(manuscript,"scripts/plot_supplement_S3.R"),
    "^  p <- ggplot","^  stopifnot\\(isTRUE\\(capabilities")),environment())
  save_fig(p,"Figure_S1_missingness",13,25)
  pub(displayed,"Figure_S1_missingness")

  sel <- fread(file.path(model_root,"MIMIC-IV_2至7类模型比较.csv"))[
    ,.(ng=k,BIC,APPA,entropy,min_MPCMP=min_class_APPA,min_class_proportion=min_class_fraction)]
  previous <- "修改_1/R1-M2_MIMIC新版mVNERi_LCMM"
  eval(parse(text=read_block(file.path(model_root,"summarize_transfer.R"),"^make_times <-","^probabilities <-")),environment())
  converged <- fread(file.path(model_root,"新队列完整优化.csv"))[
    conv==1L & is.finite(logLik)][order(k,-logLik,run),.SD[1L],by=k]
  cls <- rbindlist(lapply(sel$ng,function(k) {
    run_no <- converged$run[match(k,converged$k)]
    candidate <- readRDS(file.path(model_root,"private",sprintf("refit_K%d_%02d.rds",k,run_no)))$fit
    candidate$call$ng <- k
    candidate_map <- map_to_previous(candidate,k)
    assignment <- candidate_map[candidate$pprob$class]
    if(k==6L) stopifnot(identical(assignment,post[["MIMIC-IV"]]$display[match(candidate$pprob$id,post[["MIMIC-IV"]]$id)]))
    data.table(ng=k,class=seq_len(k),assigned_proportion=tabulate(assignment,nbins=k)/nrow(candidate$pprob))
  }))
  stopifnot(identical(sel$ng,2:7),all(abs(cls[,sum(assigned_proportion),by=ng]$V1-1)<1e-12))
  template <- read_block(file.path(manuscript,"scripts/plot_supplement_S1.R"),"^  line_blue <-","^  save_plot <-")
  template <- sub("c(10000, 12500, 15000, 17500)","pretty(sel$BIC,5)",template,fixed=TRUE)
  eval(parse(text=template),environment())
  save_fig(selection,"Figure_S2_AB_model_selection",12,6.4)
  save_fig(proportion_plot,"Figure_S2_C_class_proportions",12,4.8)
  pub(sel,"Figure_S2_model_selection")
  pub(cls,"Figure_S2_class_proportions")

  external <- rbindlist(lapply(c("eICU","HiRID"),function(db) {
    frozen <- post[[db]]
    recal <- fread(file.path(private,paste0(db,"_Figure7_recalibration_only_posterior.csv")))
    stopifnot(!anyDuplicated(recal$id),setequal(frozen$id,recal$id),all(recal$display %in% 1:6))
    a <- frozen$display
    b <- recal$display[match(frozen$id,recal$id)]
    changed <- sum(a!=b)
    stopifnot(changed==c(eICU=28L,HiRID=86L)[[db]])
    counts <- as.data.table(table(frozen=factor(a,levels=1:6),recalibrated=factor(b,levels=1:6)))
    counts[,percent:=100*N/sum(N),by=frozen]
    counts[, `:=`(database=db,cohort_n=length(a),changed=changed,agreement=100*mean(a==b))]
    counts
  }))
  stopifnot(all(abs(external[,sum(percent),by=.(database,frozen)]$V1-100)<1e-9))
  pub(external,"Figure_S7_transition_counts")
  plots <- lapply(c("eICU","HiRID"),function(db) {
    d <- external[database==db]
    d[,label:=sprintf("%d\n%.1f%%",N,percent)]
    ggplot(d,aes(recalibrated,frozen,fill=percent))+
      geom_tile()+
      geom_text(aes(label=label,colour=percent>55),size=3.15,family="Helvetica",show.legend=FALSE)+
      scale_colour_manual(values=c("FALSE"="#17212B","TRUE"="white"))+
      scale_fill_gradientn(colours=c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"),
                           limits=c(0,100),breaks=seq(0,100,20))+
      scale_x_discrete(labels=class_levels,expand=c(0,0))+
      scale_y_discrete(limits=rev(as.character(1:6)),labels=rev(class_levels),expand=c(0,0))+
      coord_fixed()+
      labs(title=sprintf("%s: agreement %.2f%%",db,d$agreement[1]),
           x="Recalibrated class",y="Frozen class",fill="Within frozen class (%)")+
      theme_classic(base_family="Helvetica",base_size=12)+
      theme(plot.title=element_text(hjust=.5,face="bold",size=14),
            legend.position=if(db=="HiRID") "right" else "none",
            legend.title=element_text(angle=90,hjust=.5),
            plot.margin=margin(4,8,8,8))+
      guides(fill=guide_colourbar(barheight=unit(3.3,"in"),barwidth=unit(.18,"in"),
                                 theme=theme(legend.title.position="right")))
  })
  save_fig(arrangeGrob(grobs=plots,ncol=2,widths=c(1,1.23)),
           "Figure_S7_external_reclassification",12.2,5.4)
  pdf_file <- file.path(fig,"Figure_S7_external_reclassification.pdf")
  page_details <- system2("pdfinfo",shQuote(pdf_file),stdout=TRUE)
  if(any(grepl("^Pages:[[:space:]]+2$",page_details))) {
    first <- system2("pdftotext",c("-f","1","-l","1",shQuote(pdf_file),"-"),stdout=TRUE)
    stopifnot(!any(grepl("[[:alnum:]]",first)))
    separated <- tempfile(pattern="vneri-s7-page-")
    stopifnot(system2("pdfseparate",c("-f","2","-l","2",shQuote(pdf_file),paste0(separated,"%d.pdf")))==0L,
              file.rename(paste0(separated,"2.pdf"),pdf_file))
  }
  cat("TABLE 1 AND FIGURES S1, S2, S7 COMPLETE IN RSTUDIO\n")
})
