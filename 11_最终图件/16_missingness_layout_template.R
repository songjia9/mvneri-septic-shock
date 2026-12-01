# Horizontal grouped bars for 63 of the 65 assessed characteristics. Run in RStudio.
render_s3_missingness <- function() {
  stopifnot(Sys.getenv('RSTUDIO')=='1')
  library(data.table)
  library(ggplot2)
  root <- '/path/to/VNERi'
  pub <- file.path(root,'Manuscript_results_20261029')
  td <- file.path(pub,'table_expansion_20261031')
  ad <- file.path(pub,'audit/figureS3_missingness_20261101')
  fig <- file.path(pub,'supplement/figures')
  rd <- function(p)fread(p,na.strings=c('','NA','NaN','NULL'))
  sources <- c(file.path(pub,'main/tables/Table_1_cohort_characteristics.csv'),
               file.path(td,'audit/table_variable_specification.csv'),
               file.path(td,'tables/Figure_S3_all_assessed_missingness.csv'),
               file.path(root,'数据和代码/table_expansion_20261031/private/table_analysis_data.rds'))
  hashes <- tools::md5sum(sources)
  tab <- rd(sources[1]);spec <- rd(sources[2])[missingness_figure==TRUE]
  saved <- rd(sources[3]);full <- as.data.table(readRDS(sources[4]))
  stopifnot(nrow(spec)==65L,nrow(tab)==60L,
            identical(spec[main==TRUE,label],tab$Characteristic),
            !'sofa_non_cv' %in% spec$variable,!any(grepl('_',spec$label,fixed=TRUE)))
  dbs <- c('mimic','eicu','hirid')
  ns <- c(mimic=4871L,eicu=976L,hirid=1902L)
  colors <- c(mimic='#2166AC',eicu='#E58632',hirid='#3C9B70')
  db_labels <- c(mimic='MIMIC-IV (n = 4,871)',eicu='eICU-CRD (n = 976)',hirid='HiRID (n = 1,902)')
  stopifnot(all(vapply(dbs,function(db)nrow(full[database==db]),integer(1))==ns))
  counted <- rbindlist(lapply(seq_len(nrow(spec)),function(i){
    v <- spec$variable[i]
    rbindlist(lapply(dbs,function(db){
      x <- full[database==db][[v]]
      n <- length(x);observed <- sum(is.finite(x))
      data.table(variable=v,group=db,n_total=n,n_observed=observed,n_missing=n-observed,
                 missing_percent=100*(n-observed)/n,Characteristic=spec$label[i],
                 Section=spec$section[i],row_order=i,unavailable=observed==0L,
                 retained_in_Table1=spec$main[i])
    }))
  }))
  verified <- merge(counted,saved,by=c('variable','group'),suffixes=c('','_saved'))
  stopifnot(nrow(verified)==195L,!anyDuplicated(counted[,.(variable,group)]),
            all(verified$n_missing==verified$n_missing_saved),
            all(verified$n_observed==verified$n_observed_saved),
            all(verified$n_total==verified$n_total_saved),
            all(abs(verified$missing_percent-verified$missing_percent_saved)<1e-10),
            counted[group=='eicu'&variable=='temp',n_missing]==0L)
  counted[,group:=factor(group,levels=dbs)]
  omitted <- c('mvneri_first','valid_windows')
  display_spec <- spec[!variable %in% omitted]
  displayed <- copy(counted[!variable %in% omitted])
  stopifnot(nrow(display_spec)==63L,nrow(displayed)==189L)
  displayed[,row_order:=match(variable,display_spec$variable)]
  displayed[,y_center:=nrow(display_spec)+1-row_order]
  displayed[,y:=y_center+c(.27,0,-.27)[as.integer(group)]]
  displayed[,percent_label:=fifelse(unavailable,'Not available',
                           fifelse(missing_percent<.1,'<0.1%',sprintf('%.1f%%',missing_percent)))]
  displayed[n_missing==0L,percent_label:='0%']
  # Unavailable fields are labelled explicitly at 100%, never treated as observed zeros.
  p <- ggplot(displayed,aes(x=missing_percent,y=y,fill=group)) +
    geom_vline(xintercept=c(0,20,60,80,100),colour='#E7E7E7',linewidth=.25) +
    geom_vline(xintercept=40,colour='red',linetype='dashed',linewidth=.55) +
    geom_col(data=displayed[unavailable==FALSE],orientation='y',width=.23) +
    geom_col(data=displayed[unavailable==TRUE],orientation='y',width=.23,alpha=.30) +
    geom_text(data=displayed[unavailable==TRUE],aes(x=99,label='Not available'),
              hjust=1,size=2.5,family='Helvetica',colour='#303030',show.legend=FALSE) +
    geom_text(data=displayed[n_missing>0L&unavailable==FALSE],
              aes(x=missing_percent+.65,label=percent_label),hjust=0,size=2.6,
              family='Helvetica',colour='black',show.legend=FALSE) +
    scale_fill_manual(values=colors,breaks=dbs,labels=db_labels,name=NULL) +
    scale_x_continuous(breaks=seq(0,100,20),labels=function(x)paste0(x,'%'),
                       limits=c(0,105),expand=expansion(mult=0),sec.axis=dup_axis(name=NULL)) +
    scale_y_continuous(breaks=nrow(display_spec)+1-seq_len(nrow(display_spec)),labels=display_spec$label,
                       limits=c(.35,nrow(display_spec)+.65),expand=expansion(mult=0)) +
    labs(x='Missing data (%)',y=NULL,title='Missingness across the three databases') +
    theme_classic(base_family='Helvetica',base_size=12) +
    theme(plot.title=element_text(face='bold',size=17,margin=margin(b=12)),
          axis.text.y=element_text(size=11,colour='black',margin=margin(r=9)),
          axis.text.x=element_text(size=11,colour='black'),axis.title.x=element_text(size=13,margin=margin(t=10)),
          axis.ticks.y=element_blank(),axis.line.y=element_blank(),
          panel.grid.major.x=element_blank(),
          panel.grid.major.y=element_line(colour='#F1F1F1',linewidth=.2),
          legend.position='top',legend.direction='horizontal',legend.justification='left',
          legend.text=element_text(size=11),legend.key.width=unit(.65,'cm'),
          plot.margin=margin(16,22,15,15)) +
    guides(fill=guide_legend(nrow=1,override.aes=list(alpha=1)))
  stopifnot(isTRUE(capabilities('aqua')))
  grDevices::quartz(type='pdf',file=file.path(fig,'Figure_S3_missingness.pdf'),
                   width=13,height=25,family='Helvetica',title='Figure S3. Missingness across the three databases')
  print(p);dev.off()
  ggsave(file.path(fig,'Figure_S3_missingness.png'),p,width=13,height=25,dpi=300,device=ragg::agg_png,bg='white')
  ggsave(file.path(ad,'Figure_S3_missingness_preview_1.png'),p,width=13,height=25,dpi=140,device=ragg::agg_png,bg='white')
  fwrite(counted[order(row_order,group),.(variable,Characteristic,Section,group,n_total,n_observed,
                   n_missing,missing_percent,unavailable,retained_in_Table1)],
         file.path(ad,'Table1_missingness_verified.csv'))
  fwrite(displayed[order(row_order,group),.(variable,Characteristic,Section,group,n_total,n_observed,
                   n_missing,missing_percent,unavailable,retained_in_Table1)],
         file.path(ad,'Figure_S3_displayed_missingness.csv'))
  stopifnot(identical(hashes,tools::md5sum(sources)))
  writeLines(c('65 assessed variables; 195 cohort-variable comparisons verified.',
               '63 variables displayed; mvneri_first and valid_windows omitted from the figure only.',
               'The 40% background reference line is red and dashed.',
               'Horizontal grouped bars: x=missing percentage, y=Table 1 variable names; three database colours.',
               'Five excluded Table 1 variables remain in Figure S3; no baseline non-CV SOFA or imputation density panels.',
               'eICU median temperatures supplied in eicu_export_7565_20261101_224552.xlsx; 976 observed, zero missing.',
               'No imputation or regression refitting.',
               paste('Completed in RStudio:',Sys.getenv('RSTUDIO')),capture.output(sessionInfo())),
             file.path(ad,'RStudio_receipt.txt'))
  print(p)
  cat('S3 HORIZONTAL GROUPED BARS COMPLETE\n')
}
render_s3_missingness()
