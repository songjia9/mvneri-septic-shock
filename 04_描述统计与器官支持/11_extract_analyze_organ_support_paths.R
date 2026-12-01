local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(grid)
    library(gridExtra)
  })
  setDTthreads(2)
  project <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  out <- file.path(project, "V8对齐图表")
  clinical <- "数据和代码/tv_extraction_mimiciv_v1.0_results"
  historic <- "Manuscript_results_20261029/audit/figure5_recheck/reconstructed_landmark_treatment.csv"
  db <- "/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db"
  duckdb <- "/opt/homebrew/bin/duckdb"

  raw <- fread(file.path(out, "private/Figure_3_4/MIMIC_landmark.csv"),
               select = c("stay_id", "subject_id", "hadm_id", "tv", "landmark_time", "trajectory_class",
                          "icu_death", "hosp_death", "hosp_time_valid"))
  setnames(raw, "trajectory_class", "class")
  setorder(raw, stay_id)
  posterior <- fread(file.path(project, "private/MIMIC-IV_posterior.csv"), select = c("id", "display"))
  stopifnot(nrow(raw) == 4540L, !anyDuplicated(raw$stay_id), !anyDuplicated(raw$subject_id),
            nrow(posterior) == 4863L, !anyDuplicated(posterior$id), all(raw$stay_id %in% posterior$id),
            identical(raw$class, paste0("C", posterior$display[match(raw$stay_id, posterior$id)])),
            all(raw$landmark_time == raw$tv + 86400),
            all(raw$icu_death %in% 0:1), sum(raw$icu_death) == 1123L,
            all(raw$hosp_death %in% 0:1), sum(raw$hosp_death) == 1366L)

  # Reuse the V8 SQL verbatim for treatment definitions, substituting the current cohort only.
  sql <- readLines(file.path(clinical, "sql04b_outcomes_duckdb_v1.0.sql"), warn = FALSE)
  start <- grep("^CREATE TEMP TABLE st_stays AS", sql)
  end <- grep("^GROUP BY c[.]stay_id;$", sql)
  stopifnot(length(start) == 1L, length(end) == 1L, end > start, file.exists(db), file.exists(duckdb))
  scratch <- tempfile(pattern = "figure5_", tmpdir = file.path(out, "private"))
  stopifnot(dir.create(scratch, mode = "0700"))
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  paths <- file.path(scratch, c("cohort.csv", "extract.sql", "flags.csv"))
  quoted <- function(path) paste0("'", gsub("'", "''", normalizePath(dirname(path)), fixed = TRUE), "/", basename(path), "'")
  fwrite(raw[, .(stay_id, hadm_id, tv)], paths[1], dateTimeAs = "write.csv")
  writeLines(c(".bail on", "SET threads=4;",
               paste0("CREATE TEMP TABLE cohort AS SELECT stay_id, hadm_id, CAST(tv AS TIMESTAMP) AS tv FROM ",
                      "read_csv_auto(", quoted(paths[1]), ");"),
               sql[start:end], paste0("COPY tx TO ", quoted(paths[3]), " (HEADER);")), paths[2])
  stopifnot(system2(duckdb, c("-readonly", shQuote(db), "-f", shQuote(paths[2]))) == 0L)
  flags <- c("vent_24h", "steroid_24h", "crrt_24h")
  fresh <- fread(paths[3])
  stopifnot(nrow(fresh) == nrow(raw), !anyDuplicated(fresh$stay_id), setequal(fresh$stay_id, raw$stay_id),
            all(vapply(fresh[, flags, with = FALSE], function(v) all(v %in% 0:1), logical(1))))
  archived <- fread(historic, select = c("stay_id", "tv", flags, "icu_death", "hosp_death"))
  archived <- archived[match(raw$stay_id, stay_id)]
  fresh <- fresh[match(raw$stay_id, stay_id)]
  stopifnot(identical(archived$stay_id, raw$stay_id), identical(fresh$stay_id, raw$stay_id),
            all(archived$tv == raw$tv), all(archived$icu_death == raw$icu_death),
            all(archived$hosp_death == raw$hosp_death))
  differences <- vapply(flags, function(name) sum(fresh[[name]] != archived[[name]]), integer(1))
  raw[, (flags) := fresh[, flags, with = FALSE]]
  raw[, treatment_count := vent_24h + steroid_24h + crrt_24h]
  raw[, treatment_pattern := paste0("V", vent_24h, "-S", steroid_24h, "-C", crrt_24h)]

  levels_intensity<-c('Low (0)','Moderate (1)','High (2)','Highest (3)')
  class_colors <- c(C1="#144b8b",C2="#d73027",C3="#30a02c",
                    C4="#178fa7",C5="#865394",C6="#ef9b80")
  intensity_colors <- c("Low (0)"="#0072B2","Moderate (1)"="#F0E442",
                        "High (2)"="#D55E00","Highest (3)"="#CC79A7")
  outcome_colors <- c("Survived"="#6eae81","Died"="#c75454")

  node_layout <- function(names, values, stage, total, gap=.015) {
    unit <- (1-gap*(length(names)-1))/total
    low <- cumsum(c(0,head(values*unit+gap,-1)))
    data.frame(stage=stage,name=names,n=as.integer(values),low=low,
               high=low+values*unit,unit=unit,stringsAsFactors=FALSE)
  }
  ribbon <- function(from, to, low0, high0, low1, high1, id, color, unit) {
    u <- seq(0,1,length.out=32)
    smooth <- u*u*(3-2*u)
    x <- from+(to-from)*u
    ylo <- low0+(low1-low0)*smooth
    yhi <- high0+(high1-high0)*smooth
    data.frame(x=c(x,rev(x)),y=c(ylo,rev(yhi)),id=id,color=color,
               n=(high0-low0)/unit)
  }
  make_alluvial <- function(x, event, name) {
    x$outcome <- ifelse(x[[event]]==1,"Died","Survived")
    class_names <- paste0("C",1:6)
    status_names <- c("Survived","Died")
    nodes <- rbind(
      node_layout(class_names,as.integer(table(factor(x$class,levels=class_names))),0,nrow(x)),
      node_layout(levels_intensity,as.integer(table(factor(x$treatment_intensity,levels=levels_intensity))),1,nrow(x)),
      node_layout(status_names,as.integer(table(factor(x$outcome,levels=status_names))),2,nrow(x)))
    key <- function(stage,label) which(nodes$stage==stage & nodes$name==label)
    offsets_left <- setNames(rep(0,length(class_names)),class_names)
    offsets_mid_in <- setNames(rep(0,length(levels_intensity)),levels_intensity)
    offsets_mid_out <- offsets_mid_in
    offsets_right <- setNames(rep(0,length(status_names)),status_names)
    lines <- list(); k <- 0L
    # Source class and destination intensity each partition their nodes exactly.
    for (cl in class_names) for (lvl in levels_intensity) {
      n <- sum(x$class==cl & x$treatment_intensity==lvl)
      if (!n) next
      a <- key(0,cl); b <- key(1,lvl)
      h0 <- n*nodes$unit[a]
      h1 <- n*nodes$unit[b]
      y0 <- nodes$low[a]+offsets_left[[cl]]
      y1 <- nodes$low[b]+offsets_mid_in[[lvl]]
      k <- k+1L
      lines[[k]] <- ribbon(.055,.945,y0,y0+h0,y1,y1+h1,k,class_colors[[cl]],nodes$unit[a])
      offsets_left[[cl]] <- offsets_left[[cl]]+h0
      offsets_mid_in[[lvl]] <- offsets_mid_in[[lvl]]+h1
    }
    for (lvl in levels_intensity) for (status in status_names) {
      n <- sum(x$treatment_intensity==lvl & x$outcome==status)
      if (!n) next
      a <- key(1,lvl); b <- key(2,status)
      h0 <- n*nodes$unit[a]
      h1 <- n*nodes$unit[b]
      y0 <- nodes$low[a]+offsets_mid_out[[lvl]]
      y1 <- nodes$low[b]+offsets_right[[status]]
      k <- k+1L
      lines[[k]] <- ribbon(1.055,1.945,y0,y0+h0,y1,y1+h1,k,
                           intensity_colors[[lvl]],nodes$unit[a])
      offsets_mid_out[[lvl]] <- offsets_mid_out[[lvl]]+h0
      offsets_right[[status]] <- offsets_right[[status]]+h1
    }
    stopifnot(all(abs(offsets_left - (nodes$high[nodes$stage==0]-nodes$low[nodes$stage==0]))<1e-8),
              all(abs(offsets_mid_in - (nodes$high[nodes$stage==1]-nodes$low[nodes$stage==1]))<1e-8),
              all(abs(offsets_mid_out - (nodes$high[nodes$stage==1]-nodes$low[nodes$stage==1]))<1e-8),
              all(abs(offsets_right - (nodes$high[nodes$stage==2]-nodes$low[nodes$stage==2]))<1e-8))
    ribbons <- do.call(rbind,lines)
    nodes$x <- nodes$stage
    nodes$fill <- c(unname(class_colors[nodes$name[nodes$stage==0]]),
                    unname(intensity_colors[nodes$name[nodes$stage==1]]),
                    unname(outcome_colors[nodes$name[nodes$stage==2]]))
    nodes$label <- paste0(nodes$name,"\nn=",format(nodes$n,big.mark=",",trim=TRUE))
    middle <- nodes$stage==1
    nodes$label[middle] <- paste0(sub(" \\(.*", "", nodes$name[middle]),
                                  "\nn=",format(nodes$n[middle],big.mark=",",trim=TRUE))
    nodes$text_angle <- ifelse(middle & nodes$name!="Highest (3)",90,0)
    nodes$text_size <- ifelse(middle & nodes$name=="Highest (3)",1.7,3.1)
    nodes$text_color <- ifelse(nodes$name=="Moderate (1)","#1a1a1a","white")
    g <- ggplot()+
      geom_polygon(data=ribbons,aes(x=x,y=y,group=id),fill=ribbons$color,alpha=.42,
                   colour=NA)+
      geom_rect(data=nodes,aes(xmin=x-.055,xmax=x+.055,ymin=low,ymax=high),
                fill=nodes$fill,color="white",linewidth=.3)+
      geom_text(data=nodes,aes(x=x,y=(low+high)/2,label=label,size=text_size,angle=text_angle),
                color=nodes$text_color,
                lineheight=.9,fontface="bold")+
      scale_size_identity()+
      scale_x_continuous(breaks=0:2,labels=c("Trajectory class","Treatment intensity",
                                             if(event=="icu_death") "ICU outcome" else "Hospital outcome"),
                         limits=c(-.10,2.10),expand=c(0,0))+
      scale_y_continuous(limits=c(0,1.02),expand=c(0,0))+
      labs(title=paste0("MIMIC-IV: trajectory class, 24-hour treatment and ",name),
           subtitle=NULL)+
      theme_minimal(base_size=13)+
      theme(panel.grid=element_blank(),axis.title=element_blank(),axis.text.y=element_blank(),
            axis.ticks=element_blank(),plot.title=element_text(face="bold"))
    # Anchor the title to the actual left edge of the trajectory rectangles.
    g<-ggplotGrob(g)
    ti<-which(g$layout$name=="title")
    g$grobs[[ti]]$children[[1]]$x<-unit((-.055-(-.10))/(2.10-(-.10)),"npc")
    g$grobs[[ti]]$children[[1]]$hjust<-0
    # Keep the V8 title-row height already stored in the layout and change the drawn font only.
    g$grobs[[ti]]$children[[1]]$gp$font<-gpar(fontface="plain")$font
    g
  }

  raw[, treatment_intensity := levels_intensity[treatment_count + 1L]]
  result <- function(data, stem) fwrite(data, file.path(out, "tables", paste0("Figure_5_", stem, ".csv")), na = "")
  by_count <- raw[, .(patients = .N, percent_total = 100 * .N / nrow(raw),
                     icu_deaths = sum(icu_death), icu_mortality_pct = 100 * mean(icu_death),
                     hospital_deaths = sum(hosp_death), hospital_mortality_pct = 100 * mean(hosp_death)),
                  keyby = .(treatment_count, treatment_intensity)]
  by_class <- raw[, .(patients = .N, ventilatory_support = sum(vent_24h),
                     iv_corticosteroid_prescription = sum(steroid_24h), crrt = sum(crrt_24h),
                     icu_deaths = sum(icu_death), hospital_deaths = sum(hosp_death)), keyby = class]
  detail <- raw[, .(patients = .N, icu_deaths = sum(icu_death), hospital_deaths = sum(hosp_death)),
                keyby = .(class, treatment_count, treatment_intensity, treatment_pattern)]
  stopifnot(nrow(by_count) == 4L, nrow(by_class) == 6L, sum(detail$patients) == nrow(raw),
            sum(by_count$icu_deaths) == 1123L, sum(by_count$hospital_deaths) == 1366L)
  result(by_count, "support_intensity_overall")
  result(by_class, "support_by_class")
  result(detail, "support_patterns_by_class")
  fwrite(data.table(field = flags, cohort_n = nrow(raw), changed_vs_V8_flag = unname(differences)),
         file.path(out, "audit/Figure_5_support_extraction_check.csv"))

  figure <- arrangeGrob(make_alluvial(raw, "icu_death", "ICU outcome"),
                        make_alluvial(raw, "hosp_death", "hospital outcome"), ncol = 2)
  target <- file.path(out, "figures/Figure_5_support_intensity")
  ggsave(paste0(target, ".pdf"), figure, device = grDevices::pdf, width = 24, height = 8.5, bg = "white")
  # Rasterize the vector PDF with the same renderer and density as the submitted V8.
  raster <- file.path(scratch, "figure5")
  stopifnot(system2("/opt/homebrew/bin/pdftoppm",
                    c("-f", "1", "-l", "1", "-singlefile", "-r", "600", "-tiff",
                      "-tiffcompression", "lzw", shQuote(paste0(target, ".pdf")), shQuote(raster))) == 0L,
            file.copy(paste0(raster, ".tif"), paste0(target, ".tiff"), overwrite = TRUE))
  stopifnot(system2("/usr/bin/sips", c("-s", "format", "jpeg", "-s", "formatOptions", "best",
                                     "-s", "dpiWidth", "600", "-s", "dpiHeight", "600",
                                     shQuote(paste0(target, ".tiff")), "--out", shQuote(paste0(target, ".jpg"))),
                    stdout = FALSE) == 0L)
  stopifnot(all(file.size(paste0(target, c(".pdf", ".jpg", ".tiff"))) > 0))
  writeLines(c("RStudio: 1",
               "Refitted MIMIC-IV trajectories, 4,540 landmark patients; ICU deaths 1,123; hospital deaths 1,366.",
               "Support flags re-extracted read-only from MIMIC-IV 3.1 using the V8 SQL definitions.",
               "Support score = any invasive/noninvasive/tracheostomy ventilation + overlapping IV steroid prescription + CRRT.",
               "ICU and hospital use known binary outcomes; the single invalid hospital follow-up time does not exclude its binary outcome.",
               "Original V8 Figure 5 layout, ribbons, labels, colors, panel order and dimensions reused."),
             file.path(out, "audit/Figure_5_execution.txt"))
  grid.newpage()
  grid.draw(figure)
  print(by_count)
  cat("Figure 5: V8-style organ-support panels and updated counts verified.\n")
})
