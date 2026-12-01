local({
  suppressPackageStartupMessages(library(data.table))
  dir <- "修改_1/V15_地标联动核查_20261128"
  rev <- "修改_1/V14_地标前协变量修正_20261128"
  old <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  fluids <- "数据和代码/septic_shock_mimiciv/fluid_heterogeneity_v1_1"
  p <- fread(file.path(old, "private/MIMIC-IV_posterior.csv"), select = c("id","display"))
  setnames(p, "id", "stay_id")
  times <- fread(file.path(fluids, "inputs/cohort_times.csv"), select = c("stay_id","tv"))[p, on = "stay_id"]
  m <- fread(file.path(fluids, "audit/lactate_source_records.csv"))[times, on = "stay_id", nomatch = 0L]
  m <- m[, .(baseline_lactate = {
    kept <- lactate[charttime <= tv + 86400]
    if (length(kept)) max(kept) else NA_real_
  }), by = .(stay_id, display)]
  h <- fread(file.path(rev, "private/main_hirid.csv"), select = c("patientid", "baseline_lactate"))
  e <- fread("数据和代码/model4871_refresh_20261018/eicu/landmark_covariates_976.csv",
             select = c("patientunitstayid", "baseline_lactate"))
  ep <- fread(file.path(old, "private/eICU_posterior.csv"), select = "id")
  e <- e[match(ep$id, patientunitstayid)]
  stopifnot(!anyNA(e$patientunitstayid), nrow(m) == 4863L, nrow(e) == 609L, nrow(h) == 1877L,
            sum(is.na(m$baseline_lactate)) == 2L, sum(is.na(e$baseline_lactate)) == 51L,
            !anyNA(h$baseline_lactate))
  m[, trajectory := paste0("C",display)]
  combined <- rbindlist(list(m[, .(baseline_lactate)], e[, .(baseline_lactate)], h[, .(baseline_lactate)]),
                        idcol = "database")
  dbs <- c("mimic", "eicu", "hirid")
  combined[, database := dbs[database]]
  script <- readLines("数据和代码/table_expansion_20261031/scripts/08_tables_RStudio.R")
  a <- grep("^fmtp<-", script)
  b <- grep("^t1<-", script)
  eval(parse(text = script[a:(b-1L)]), envir = environment())
  spec <- data.table(variable = "baseline_lactate", type = "continuous", digits = 1L,
                     section = "Severity scores", label = "Lactate, mmol/L (maximum through the 24-h landmark)",
                     missingness_figure = TRUE)
  fwrite(maketable(combined, "database", dbs, "Table 1", spec), file.path(dir, "results/lactate_table1.csv"))
  fwrite(maketable(m, "trajectory", paste0("C",1:6), "Table S1", spec), file.path(dir, "results/lactate_tables1.csv"))
  fwrite(rbindlist(tests), file.path(dir, "results/lactate_tests.csv"))
  fwrite(rbindlist(missing), file.path(dir, "results/lactate_missingness.csv"))
  display <- fread(file.path(old,"V8对齐图表/V8更新_表1_图S1_S2_S4_S7/audit/Figure_S1_missingness.csv"))
  display[variable == "baseline_lactate" & group == "mimic", c("n_observed","n_missing","missing_percent","percent_label") :=
            list(4861L,2L,100*2/4863,"0.04%")]
  display[variable == "baseline_lactate", Characteristic := "Lactate (maximum through landmark)"]
  fwrite(display, file.path(dir,"results/Figure_S1_missingness.csv"))
})
