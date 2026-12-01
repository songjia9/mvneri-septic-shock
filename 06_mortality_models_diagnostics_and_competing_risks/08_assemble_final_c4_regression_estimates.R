local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid); library(gridExtra)})
  out <- "修改_1/V15_地标联动核查_20261128/results"
  audit <- out
  rev <- "修改_1/V14_地标前协变量修正_20261128/results"
  release <- "修改_1/总结_1/V15版材料"
  old <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
  arch4 <- file.path(old, "audit/Figure_4_OR_values_C4_HiRID_approximate_landmark.csv")
  archs <- file.path(old, "V8更新_表1_图S1_S2_S4_S7/audit")
  rd <- function(p) fread(p, na.strings = c("", "NA", "NaN"))
  get_block <- function(path, start, stop) {
    lines <- readLines(path, warn = FALSE)
    a <- which(startsWith(lines, start))[1L]
    b <- which(startsWith(lines, stop))[1L]
    stopifnot(is.finite(a), is.finite(b), a < b)
    lines[a:(b - 1L)]
  }
  v14 <- rd(arch4)
  ref <- v14[!(grepl("^MIMIC",database) & model != "Model1") & !grepl("^HiRID",database)]
  m <- rd(file.path(rev,"main_effects.csv"))[kind=="Firth logistic", .(
    database="MIMIC-IV v3.1", outcome=ifelse(outcome=="ICU","icu","hospital"),
    model, term, n, events, estimate, OR=ratio, lower, upper, p_value,
    method="Firth logistic", ci_method, class=sub("^trajectory_class","",term))]
  h_old <- v14[grepl("^HiRID", database) & model=="Model1"]
  h <- rd(file.path(out,"HiRID_S15_all_terms.csv"))[cohort=="anytime" & model=="Model2" &
    grepl("^trajectory_class",term), .(database="HiRID v1.1.1", outcome="icu", model, term, n, events,
      estimate, OR=ratio, lower, upper, p_value, method="Ordinary logistic",
      ci_method="Rubin pooled Wald",class=sub("^trajectory_class","",term))]
  z4 <- rbindlist(list(ref,m,h_old,h),use.names=TRUE)
  stopifnot(nrow(z4)==70L, nrow(z4[grepl("^HiRID", database) & model=="Model3"])==0L)
  fwrite(z4,file.path(out,"V15_Figure_4_values.csv"))
  old_range <- c(min(v14$lower)*.94, max(2.2,max(v14$upper)*1.07))
  plot4 <- get_block("Manuscript_results_20261029/scripts/plot_figure4_OR.R","db4<-","ggsave")
  plot4 <- plot4[!startsWith(plot4,"stopifnot")]
  plot4 <- gsub("'C4','C6'","'C5','C6'",plot4,fixed=TRUE)
  plot4 <- gsub("class!='C5'","class!='C4'",plot4,fixed=TRUE)
  plot4 <- gsub("class=='C5'","class=='C4'",plot4,fixed=TRUE)
  plot4 <- gsub("Reference: C5","Reference: C4",plot4,fixed=TRUE)
  plot4[startsWith(plot4,"xlo4")] <- "xlo4<-min(old_range[1],min(z4$lower)*.94)"
  plot4[startsWith(plot4,"xhi4")] <- "xhi4<-max(old_range[2],max(z4$upper)*1.07)"
  plot4[startsWith(plot4,"br4")] <- "br4<-c(.002,.005,.01,.02,.05,.1,.25,.5,1,2,5,10,20,50);br4<-br4[br4>=xlo4 & br4<=xhi4]"
  # Add an explicit note in the empty lower slot of the ICU Model 3 panel.
  ii <- which(startsWith(trimws(plot4),"pg<-"))
  plot4[ii] <- paste0(
    ' if(ep=="icu" && md=="Model3") q<-q+annotate("text",x=.03,y=.64,label="HiRID: Model 2 only",',
    ' hjust=0,colour="#2A8B70",size=3.1,family="Helvetica"); ', trimws(plot4[ii]))
  eval(parse(text=plot4), envir=environment())
  ggsave(file.path(release,"主图_V15/TIFF/Figure_04_logistic_forest.tiff"),p4,width=17,height=11,
         device=ragg::agg_tiff,dpi=300,compression="lzw",bg="white")

  new_m <- rd(file.path(rev,"main_effects.csv"))[kind=="Cox" & grepl("^trajectory_class",term),
    .(outcome=ifelse(outcome=="ICU","icu_death","hosp_death"),model,term,n,events,ratio,
      conf_low=lower,conf_high=upper,p_value,analysis="main",kind="cox")]
  old_m <- rd(file.path(archs,"Figure_S4_MIMIC_cox.csv"))[model=="Model1",
    .(outcome,model,term,n,events,ratio,conf_low,conf_high,p_value,analysis,kind)]
  fwrite(rbind(old_m,new_m),file.path(out,"Figure_S4_MIMIC_cox.csv"))
  ph <- rd(file.path(rev,"main_ph.csv"))
  ph0 <- unique(rd(file.path(archs,"Figure_S4_MIMIC_PH.csv"))[model=="Model1"])
  stopifnot(!anyDuplicated(ph0,by=c("outcome","term")),unique(ph0$imputation)==0L)
  ph[, outcome:=ifelse(outcome=="ICU","icu_death","hosp_death")]
  fwrite(rbind(ph0,ph,fill=TRUE),file.path(out,"Figure_S4_MIMIC_PH.csv"))
  rmst <- rd(file.path(rev,"adjusted_rmst.csv"))[, outcome:=ifelse(outcome=="ICU","icu_death","hosp_death")]
  fwrite(rmst,file.path(out,"Figure_S4_MIMIC_RMST.csv"))
  sources <- setNames(c(file.path(out,"Figure_S4_MIMIC_cox.csv"),
                        file.path(archs,"Figure_S4_eICU_cox.csv"),
                        file.path(out,c("Figure_S4_MIMIC_PH.csv","Figure_S4_MIMIC_RMST.csv")),
                        file.path(archs,"Figure_S4_MIMIC_competing_risk_CIF.csv")),
                      c("mimic","eicu","ph","rmst","cif"))
  save_plot <- function(p, name, w, h) {
    files <- c(Figure_S4_models123="S04_A.png",Figure_S4_PH_diagnostics="S04_B.png",Figure_S4_RMST="S04_C.png")
    if (!name %in% names(files)) return(invisible())
    ggsave(file.path(release,"supp_figures",files[[name]]),p,width=w,height=h,dpi=1800/w,
           device=ragg::agg_png,bg="white")
  }
  s4 <- get_block("Manuscript_results_20261029/scripts/plot_supplement_S4.R","  # Cox estimates","  cif <-")
  s4 <- s4[!grepl("^  if\\(forest_only\\)",s4)]
  changes <- c("c('C1','C2','C3','C4','C6')"="c('C1','C2','C3','C5','C6')",
               "4547L"="4540L","4546L"="4539L","925L"="576L","896L"="560L",
               "Reference: C5"="Reference: C4","versus C5"="versus C4",
               "if(min(z$lower)>=.04) .04 else 10^floor(log10(min(z$lower)))"="min(z$lower)*.85",
               "if(max(z$upper)<=60) 60 else 10^ceiling(log10(max(z$upper)))"="max(1.25,max(z$upper)*1.12)",
               "c(.01,.05,.2,1,5,20,50,100,200,500)"="c(.01,.02,.03,.05,.1,.2,.5,1,2,5,10,20,50)")
  for (old_text in names(changes)) s4 <- sub(old_text,changes[[old_text]],s4,fixed=TRUE)
  hit <- grepl("geom_point\\(position=position_jitter",s4)
  stopifnot(sum(hit)==1L)
  s4[hit] <- paste0("    geom_point(data=ph[model=='Model1' & term=='GLOBAL'],size=1.7)+\n",
                   "    geom_point(data=ph[model!='Model1' & term %in% c('trajectory_class','GLOBAL')],",
                   "position=position_jitter(width=.1,height=0,seed=20261102),size=1.7)+")
  hit <- grepl("scale_colour_discrete\\(breaks=names\\(outcome_labels\\)",s4)
  stopifnot(sum(hit)==1L)
  s4[hit] <- "    scale_colour_discrete(breaks=names(outcome_labels),labels=c(hosp_death='Hospital mortality (τ = 30 d)',icu_death='ICU mortality (τ = 14 d)'))+"
  eval(parse(text=s4),envir=environment())

  displayed <- rd(file.path(out,"Figure_S1_missingness.csv"))
  dbs <- c("mimic","eicu","hirid")
  displayed[, group := factor(group,levels=dbs)]
  display_spec <- unique(displayed[,.(row_order,label=Characteristic)])[order(row_order)]
  colors <- setNames(c("#2166AC","#E58632","#3C9B70"),dbs)
  db_labels <- setNames(c("MIMIC-IV (n = 4,863)","eICU-CRD (n = 609)","HiRID (n = 1,877)"),dbs)
  code <- get_block("Manuscript_results_20261029/scripts/plot_supplement_S3.R","  p <- ggplot","  stopifnot(isTRUE(capabilities")
  eval(parse(text=code),envir=environment())
  ggsave(file.path(release,"supp_figures/S01.png"),p,width=13,height=25,dpi=72,
         device=ragg::agg_png,bg="white")
  cat("V15 Figures 4, S1 and S4A–C exported\n")
})
