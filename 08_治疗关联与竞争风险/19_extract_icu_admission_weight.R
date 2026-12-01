local({
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(2)
  revision <- "修改_1"
  treatment <- file.path(revision, "R1-M1_新版液体激素Cox")
  out <- normalizePath(file.path(treatment, "敏感性分析/01_ICU入科体重/private"))
  database <- "/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db"
  analysis <- readRDS(file.path(treatment, "private/models_and_imputations.rds"))
  ids <- analysis$fluid$intervals$stay_id
  stopifnot(length(ids) == 4539L, !anyDuplicated(ids), sum(analysis$fluid$intervals$e) == 1123L)
  landmark <- fread(file.path(revision,
                              "R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"),
                    select = c("stay_id", "subject_id", "hadm_id", "trajectory_class", "tv", "landmark_time"))
  stopifnot(!anyDuplicated(landmark$stay_id))
  patients <- landmark[match(ids, stay_id)]
  stopifnot(identical(patients$stay_id, ids), !anyDuplicated(patients$subject_id))
  rm(analysis)

  # Keep all matching raw chart records for audit, including records outside
  # the admission window. Retrieve the admission time from the same ICU stay.
  cohort_file <- tempfile("cohort_", tmpdir = out, fileext = ".csv")
  raw_file <- tempfile("weights_", tmpdir = out, fileext = ".csv")
  icu_file <- tempfile("admissions_", tmpdir = out, fileext = ".csv")
  query_file <- tempfile("extract_", tmpdir = out, fileext = ".sql")
  on.exit(unlink(c(cohort_file, raw_file, icu_file, query_file)))
  fwrite(patients[, .(stay_id, subject_id, hadm_id)], cohort_file)
  sql_literal <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
  writeLines(c(
    ".bail on", "SET threads=4;",
    sprintf("CREATE TEMP TABLE cohort AS SELECT * FROM read_csv_auto(%s);", sql_literal(cohort_file)),
    sprintf(paste0("COPY (SELECT c.stay_id, c.subject_id, c.hadm_id, i.intime, i.outtime,",
                   " w.weight_admit AS derived_weight_admit",
                   " FROM cohort c LEFT JOIN mimiciv_icu.icustays i USING (stay_id, subject_id, hadm_id)",
                   " LEFT JOIN mimiciv_derived.first_day_weight w USING (stay_id, subject_id)) TO %s (HEADER);"),
            sql_literal(icu_file)),
    sprintf(paste0("COPY (SELECT c.stay_id, e.itemid, e.charttime, e.storetime, e.valuenum, e.valueuom",
                   " FROM cohort c JOIN mimiciv_icu.chartevents e USING (stay_id, subject_id, hadm_id)",
                   " WHERE e.itemid IN (226512, 226531, 224639)) TO %s (HEADER);"), sql_literal(raw_file))
  ), query_file)
  stopifnot(file.exists(database))
  status <- system2("/opt/homebrew/bin/duckdb", c("-readonly", shQuote(database), "-f", shQuote(query_file)))
  stopifnot(status == 0L, file.exists(icu_file), file.exists(raw_file))
  icu <- fread(icu_file)
  stopifnot(nrow(icu) == nrow(patients), !anyDuplicated(icu$stay_id), !anyNA(icu$intime),
            !anyNA(icu$outtime), all(icu$outtime > icu$intime))
  patients <- merge(patients, icu, by = c("stay_id", "subject_id", "hadm_id"), all.x = TRUE, sort = FALSE)
  stopifnot(nrow(patients) == 4539L, !anyNA(patients$intime))

  raw <- unique(fread(raw_file))
  raw[patients, on = "stay_id", `:=`(intime = i.intime, outtime = i.outtime)]
  stopifnot(all(raw$stay_id %in% patients$stay_id), !anyNA(raw$intime), !anyNA(raw$charttime))
  raw[, `:=`(unit = fcoalesce(tolower(trimws(valueuom)), ""),
             hours_from_icu = as.numeric(difftime(charttime, intime, units = "hours")))]
  kg_unit <- c("kg", "kgs", "kilogram", "kilograms")
  lb_unit <- c("lb", "lbs", "lbs.", "pound", "pounds")
  missing_unit <- c("", "none")
  raw[, `:=`(admission_item = itemid %in% c(226512L, 226531L),
             in_window = hours_from_icu >= -2 & hours_from_icu <= 24 & charttime <= outtime,
             kg = fcase(itemid %in% c(226512L, 224639L) & unit %chin% c(kg_unit, missing_unit), valuenum,
                        itemid == 226531L & unit %chin% c(lb_unit, missing_unit), valuenum * 0.45359237))]
  raw[, valid_kg := is.finite(kg) & between(kg, 20, 300)]
  raw[, `:=`(distance = abs(hours_from_icu), stored_order = -as.numeric(storetime))]
  setorder(raw, stay_id, distance, itemid, charttime, stored_order, kg, na.last = TRUE)
  ranked <- raw[admission_item == TRUE & in_window == TRUE & valid_kg == TRUE]
  same_rank <- ranked[, .(measurements = uniqueN(kg)), by = .(stay_id, distance, itemid, charttime, stored_order)]
  ranked[same_rank, on = .(stay_id, distance, itemid, charttime, stored_order), same_rank_n := i.measurements]
  selected <- ranked[!duplicated(stay_id)]
  valid <- selected[same_rank_n == 1L, .(stay_id, admission_weight_kg = kg,
                                        admission_weight_itemid = itemid,
                                        admission_weight_charttime = charttime,
                                        admission_weight_storetime = storetime, original_value = valuenum,
                                        original_unit = valueuom, hours_from_icu)]
  day1_daily <- raw[admission_item == FALSE & in_window == TRUE & valid_kg == TRUE & hours_from_icu >= 0]
  setorder(day1_daily, stay_id, charttime, stored_order, kg, na.last = TRUE)
  day1_daily <- day1_daily[!duplicated(stay_id),
                          .(stay_id, first_day_daily_weight_kg = kg, first_day_daily_charttime = charttime)]
  roster <- merge(patients, valid, by = "stay_id", all.x = TRUE, sort = FALSE)
  roster <- merge(roster, day1_daily, by = "stay_id", all.x = TRUE, sort = FALSE)
  roster[, weight_status := fcase(
    !is.na(admission_weight_kg) & admission_weight_itemid == 226512L, "Admission weight recorded in kg",
    !is.na(admission_weight_kg) & admission_weight_itemid == 226531L, "Admission weight recorded in lb and converted",
    stay_id %in% selected[same_rank_n > 1L, stay_id], "Conflicting admission values at same rank",
    stay_id %in% raw[admission_item == TRUE & in_window == TRUE, stay_id], "Admission record with invalid unit or value",
    stay_id %in% raw[admission_item == TRUE, stay_id], "Admission record only outside the time window",
    default = "No admission weight record")]
  stopifnot(nrow(roster) == 4539L, !anyDuplicated(roster$stay_id),
            all(roster[!is.na(admission_weight_kg), between(hours_from_icu, -2, 24) &
                         between(admission_weight_kg, 20, 300)]),
            all(abs(valid[admission_weight_itemid == 226531L, original_value * 0.45359237 - admission_weight_kg]) < 1e-8))
  setorder(roster, stay_id)
  summary <- roster[, .(cohort_n = .N, admission_weight_n = sum(!is.na(admission_weight_kg)),
                        missing = sum(is.na(admission_weight_kg)),
                        median_kg = median(admission_weight_kg, na.rm = TRUE),
                        p25_kg = quantile(admission_weight_kg, .25, na.rm = TRUE),
                        p75_kg = quantile(admission_weight_kg, .75, na.rm = TRUE),
                        admission_weight_charted_at_or_before_icu = sum(hours_from_icu <= 0, na.rm = TRUE),
                        daily_weight_available_among_missing = sum(is.na(admission_weight_kg) &
                                                                    !is.na(first_day_daily_weight_kg)),
                        pairs_with_derived_weight = sum(!is.na(admission_weight_kg) & !is.na(derived_weight_admit)),
                        pairs_agree_within_1_kg = sum(abs(admission_weight_kg - derived_weight_admit) <= 1, na.rm = TRUE))]
  source_counts <- roster[, .(n = .N), keyby = weight_status]
  class_counts <- roster[, .(cohort_n = .N, measured = sum(!is.na(admission_weight_kg)),
                             missing = sum(is.na(admission_weight_kg))), keyby = trajectory_class]
  stopifnot(sum(source_counts$n) == nrow(roster), sum(class_counts$missing) == summary$missing)
  fwrite(roster, file.path(out, "ICU_admission_weight.csv"), na = "")
  fwrite(summary, file.path(out, "admission_weight_summary.csv"))
  fwrite(source_counts, file.path(out, "admission_weight_sources.csv"))
  notes <- data.table(说明 = c(
    "队列为本轮MIMIC-IV液体分析的4,539例患者，按同一ICU入住的stay_id关联。",
    "入科体重采用标记为Admission Weight的原始记录（226512 kg或226531 lb）。在入科前2小时至入科后24小时、未出ICU的记录中，选距入科最近的有效记录。",
    "若距离相同优先kg记录，随后按记录时间和存储时间确定顺序。相同优先级的记录若体重不同则保留缺失。",
    "磅按0.45359237换算。体重范围沿用本项目的20–300 kg。ICU首日Daily Weight单列供核查。",
    "体重的原值、记录时间及项目编号与MIMIC-IV衍生入科体重一并保留，以便追溯差异。"
  ))
  tables <- list(说明 = notes, 患者入科体重 = roster, 汇总 = summary, 来源与缺失 = source_counts, 按轨迹汇总 = class_counts)
  workbook <- openxlsx::createWorkbook()
  header <- openxlsx::createStyle(fontColour = "#FFFFFF", fgFill = "#244863", textDecoration = "bold")
  for (sheet in names(tables)) {
    data <- copy(tables[[sheet]])
    for (column in names(data)[vapply(data, inherits, logical(1), "POSIXt")]) {
      set(data, j = column, value = format(data[[column]], "%Y-%m-%d %H:%M:%S", tz = "UTC"))
    }
    openxlsx::addWorksheet(workbook, sheet, gridLines = FALSE)
    openxlsx::writeData(workbook, sheet, as.data.frame(data), withFilter = sheet != "说明", headerStyle = header)
    openxlsx::freezePane(workbook, sheet, firstRow = TRUE)
    width <- if (sheet == "说明") 120 else pmin(55, pmax(14, nchar(names(data)) + 3))
    openxlsx::setColWidths(workbook, sheet, cols = seq_along(data), widths = width)
    if (sheet == "说明") {
      openxlsx::addStyle(workbook, sheet, openxlsx::createStyle(wrapText = TRUE),
                         rows = seq_len(nrow(data)) + 1, cols = 1)
      openxlsx::setRowHeights(workbook, sheet, rows = seq_len(nrow(data)) + 1, heights = 35)
    }
  }
  path <- file.path(out, "MIMIC_入ICU体重.xlsx")
  openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
  stopifnot(nrow(openxlsx::read.xlsx(path, sheet = "患者入科体重", cols = 1L)) == 4539L)
  writeLines(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")), file.path(out, "execution.txt"))
  cat("ICU admission weights extracted and checked for the 4,539-patient fluid cohort.\n")
})
