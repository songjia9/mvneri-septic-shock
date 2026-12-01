suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
Sys.setenv(TZ = "UTC")

revision <- "修改_1"
project <- file.path(revision, "R1-M1_新版治疗异质性数据提取")
previous <- file.path(project, "private")
output <- file.path(project, "v2", "private")
db <- "/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db"
landmark_file <- file.path(revision, "R1-M2_三库统一有效在药窗_LCMM",
                           "V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv")
previous_events_file <- file.path(revision, "R1-M1_液体与协变量提取",
                                  "private/source/inputevents.csv.gz")
old <- as.data.table(readRDS(file.path(revision, "R1-M1_液体协变量更新_v4",
                                      "private/R1-M1_patient_level_4547_fluid_v4.rds")))
patient <- fread(file.path(previous, "患者级数据.csv"))
cohort <- fread(landmark_file, select = c("stay_id", "tv", "landmark_time",
                                          "icu_endtime", "icu_death", "icu_time_days"))
stopifnot(nrow(patient) == 4540L, !anyDuplicated(patient$stay_id),
          !anyDuplicated(cohort$stay_id), !anyDuplicated(old$stay_id))
cohort <- cohort[match(patient$stay_id, stay_id)]
old <- old[match(patient$stay_id, stay_id)]
stopifnot(identical(patient$stay_id, cohort$stay_id), identical(patient$stay_id, old$stay_id),
          all(patient$tv == cohort$tv & patient$tv == old$tv),
          all(patient$landmark_time == cohort$landmark_time))
shift <- patient[old$intime > tv, .(stay_id, subject_id, hadm_id, trajectory_class, tv,
                                    landmark_time)]
shift[, `:=`(icu_admission = old$intime[match(stay_id, old$stay_id)],
             icu_endpoint = cohort$icu_endtime[match(stay_id, cohort$stay_id)])]
shift[, window_end := icu_admission + 24 * 3600]
stopifnot(nrow(shift) == 223L,
          setequal(shift$stay_id, patient[fluid_hours_observed < 24, stay_id]),
          all(shift$icu_endpoint >= shift$window_end),
          all(shift$window_end > shift$landmark_time))

# Extract source records with their medication/nutrition components for
# order linkage. Export only the fields used below.
load_icu_events <- function(windows, database) {
  key_file <- tempfile(tmpdir = output, fileext = ".csv")
  raw_file <- tempfile(tmpdir = output, fileext = ".csv")
  sql_file <- tempfile(tmpdir = output, fileext = ".sql")
  on.exit(unlink(c(key_file, raw_file, sql_file)))
  fwrite(windows[, .(stay_id, icu_admission, window_end)], key_file, dateTimeAs = "write.csv")
  quote_sql <- function(path) paste0("'", gsub("'", "''", normalizePath(path, mustWork = FALSE)), "'")
  sql <- sprintf(
    "COPY (
      SELECT e.stay_id,e.itemid,d.label,e.starttime,e.endtime,e.amount,e.amountuom,
             e.rate,e.rateuom,e.orderid,e.linkorderid,e.ordercategoryname,
             e.ordercomponenttypedescription,e.ordercategorydescription,e.statusdescription
      FROM read_csv_auto(%s) w
      JOIN mimiciv_icu.inputevents e USING (stay_id)
      LEFT JOIN mimiciv_icu.d_items d USING (itemid)
      WHERE e.starttime<w.window_end::TIMESTAMP
        AND COALESCE(e.endtime,e.starttime)>=w.icu_admission::TIMESTAMP-INTERVAL '24 hours'
    ) TO %s (HEADER);", quote_sql(key_file), quote_sql(raw_file))
  writeLines(c(".bail on", "SET threads=4;", sql), sql_file)
  status <- system2("/opt/homebrew/bin/duckdb",
                    c("-readonly", shQuote(database), "-f", shQuote(sql_file)))
  stopifnot(status == 0L, file.exists(raw_file))
  fread(raw_file)
}

aggregate_events <- function(events, windows, product_map) {
  e <- copy(events)
  e[, source_row := .I]
  for (column in c("ordercategoryname", "ordercomponenttypedescription", "ordercategorydescription",
                   "statusdescription", "amountuom", "label")) {
    set(e, j = column, value = fcoalesce(trimws(e[[column]]), ""))
  }
  key_columns <- c("stay_id", "itemid", "orderid", "linkorderid", "starttime", "endtime",
                   "amount", "amountuom", "rate", "rateuom", "ordercategoryname",
                   "ordercomponenttypedescription", "statusdescription")
  e <- unique(e, by = key_columns)
  e[, `:=`(
    product = product_map$product[match(itemid, product_map$itemid)],
    cat = substr(ordercategoryname, 1, 2),
    s = as.numeric(starttime), t = as.numeric(endtime),
    invalid = grepl("rewritten|cancel|not given|not started|error", statusdescription, ignore.case = TRUE),
    amount_ml = fcase(tolower(amountuom) == "ml", amount, tolower(amountuom) == "l", amount * 1000)
  )]
  blood <- c("red_cells", "cell_saver", "plasma", "platelets", "cryoprecipitate", "ivig", "factor_viia")
  e[, `:=`(mixed = ordercomponenttypedescription == "Mixed solution",
           main = ordercomponenttypedescription == "Main order parameter", duration = t - s)]
  e[, `:=`(drug_order = cat %chin% c("01", "05", "08", "10", "12") | mixed,
           stand_alone = main & ((product %chin% c("crystalloid", "colloid") & cat %chin% c("02", "03", "04")) |
                                (product %chin% blood & cat == "07")),
           carrier = mixed & cat %chin% c("01", "08", "10"),
           linked = FALSE)]
  stopifnot(all(e[carrier & !invalid, itemid] %in% c(225158L, 220949L, 225943L, 225944L, 228140L, 226089L)))
  e[unique(e[drug_order & !invalid, .(stay_id, orderid)]),
    on = .(stay_id, orderid), linked := TRUE]
  candidate <- e[stand_alone & !linked & !invalid & linkorderid > 0 & is.finite(s),
                 .(stay_id, linkorderid, source_row, a = s, b = pmax(t, s + 1, na.rm = TRUE))]
  drug <- unique(e[drug_order & !invalid & linkorderid > 0 & is.finite(s),
                   .(stay_id, linkorderid, a = s, b = pmax(t, s + 1, na.rm = TRUE))])
  if (nrow(drug) && nrow(candidate)) {
    setkey(drug, stay_id, linkorderid, a, b)
    joined <- foverlaps(candidate, drug, nomatch = NULL)
    e[source_row %in% joined[a < i.b & b > i.a, source_row], linked := TRUE]
  }
  e[windows, on = "stay_id", `:=`(lo = as.numeric(i.window_start), hi = as.numeric(i.window_end))]
  e[, `:=`(point = ordercategorydescription == "Bolus" & is.finite(duration) & between(duration, 0, 60),
           overlap = pmax(0, pmin(t, hi) - pmax(s, lo)))]
  e[, valid_time := point | (is.finite(duration) & duration > 0)]
  e <- e[!invalid & hi > lo &
           ((is.finite(overlap) & overlap > 0 & !point) | (s >= lo & s < hi & (point | !valid_time)))]
  has_input <- e[cat != "16", unique(stay_id)]
  e[, circuit := itemid %in% c(226401L, 226402L, 226403L, 227525L, 227528L, 227529L, 227536L) |
      grepl("dialysis|irrigant|flush|citrate", label, ignore.case = TRUE)]
  e[, type := fcase(
    carrier, "carrier",
    stand_alone & !circuit & !linked & !drug_order & product %chin% c("crystalloid", "colloid"), product,
    stand_alone & !circuit & !linked & !drug_order & product %chin% setdiff(blood, "factor_viia"), "blood_product"
  )]
  e <- e[!is.na(type)]
  e[, valid := is.finite(amount_ml) & amount_ml >= 0 & (valid_time | (type == "carrier" & amount_ml == 0))]
  e[, ml := fcase(valid & (point | amount_ml == 0), amount_ml,
                  valid, amount_ml * overlap / pmax(duration, 1))]
  stopifnot(all(e[valid == TRUE, is.finite(ml) & ml >= 0 & ml <= amount_ml + 1e-7]))
  totals <- e[, .(recorded_ml = sum(ml, na.rm = TRUE), unquantified = sum(!valid)), by = .(stay_id, type)]
  result <- copy(windows)
  result[, input_records_present := stay_id %in% has_input]
  for (fluid_type in c("crystalloid", "colloid", "blood_product", "carrier")) {
    values <- totals[type == fluid_type][windows, on = "stay_id"]
    result[, (paste0(fluid_type, "_recorded_ml")) := fcoalesce(values$recorded_ml, 0)]
    result[, (paste0(fluid_type, "_24h_ml")) :=
             fifelse(input_records_present & fcoalesce(values$unquantified, 0L) == 0L,
                     fcoalesce(values$recorded_ml, 0), NA_real_)]
  }
  result[, total_fluid_24h_ml := crystalloid_24h_ml + colloid_24h_ml + blood_product_24h_ml + carrier_24h_ml]
  result
}

products <- fread(file.path(revision, "R1-M1_首24h补液及输血_v2", "audit/product_dictionary_v2.csv"))
# Verify that the aggregation reproduces all full Tv windows from the prior extraction.
prior_raw <- fread(cmd = paste("/usr/bin/gzip -dc", shQuote(previous_events_file)))
original_full <- patient[fluid_hours_observed == 24, .(stay_id, window_start = tv, window_end = landmark_time)]
reference <- aggregate_events(prior_raw[stay_id %in% original_full$stay_id], original_full, products)
fluid_columns <- c("crystalloid_24h_ml", "colloid_24h_ml", "blood_product_24h_ml", "carrier_24h_ml", "total_fluid_24h_ml")
for (column in fluid_columns) {
  recorded <- patient[[column]][match(reference$stay_id, patient$stay_id)]
  stopifnot(isTRUE(all.equal(recorded, reference[[column]], tolerance = 1e-8)))
}
rm(prior_raw, reference)

stopifnot(file.exists(db))
raw <- load_icu_events(shift, db)
stopifnot(all(raw$stay_id %in% shift$stay_id), nrow(raw) > 0)
shift[, window_start := icu_admission]
recovered <- aggregate_events(raw, shift, products)
stopifnot(nrow(recovered) == 223L, uniqueN(recovered$stay_id) == 223L)
shift_summary <- rbindlist(lapply(fluid_columns, function(column) {
  value <- recovered[[column]]
  q <- quantile(value, c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
  data.table(variable = column, n = nrow(recovered), available = sum(!is.na(value)),
             missing = sum(is.na(value)), positive = sum(value > 0, na.rm = TRUE),
             p25_ml = q[1], median_ml = q[2], p75_ml = q[3])
}))
fwrite(recovered, file.path(output, "入ICU后24h液体.csv"), na = "")
fwrite(shift_summary, file.path(output, "入ICU后24h液体汇总.csv"))
cat("Read-only ICU inputevents extraction completed for", nrow(recovered), "patients.\n")

# This cohort-level imputation uses only Tv-window information for auxiliary
# fluid data. Treat the later ICU-admission window as a distinct measurement.
na_fit <- survival::survfit(survival::Surv(icu_time_days, icu_death) ~ 1,
                            data = cohort, stype = 2, ctype = 1)
mi_frame <- patient[, .(age, sex = factor(sex), trajectory_class = factor(trajectory_class),
                        charlson_index, rrt_24h_documented,
                        sofa = ordered(baseline_sofa),
                        log_lactate = log2(baseline_lactate_mmol_l),
                        icu_death = cohort$icu_death,
                        icu_cumhaz = c(0, na_fit$cumhaz)[findInterval(cohort$icu_time_days, na_fit$time) + 1L],
                        log_recorded_fluid = log1p(crystalloid_recorded_ml + colloid_recorded_ml +
                                                     blood_product_recorded_ml + carrier_recorded_ml),
                        fluid_hours_observed)]
mi_input <- as.data.frame(mi_frame)
targets <- c("sofa", "log_lactate")
covariates <- c("baseline_sofa", "baseline_lactate_mmol_l")
stopifnot(sum(is.na(mi_input$sofa)) == 94L, sum(is.na(mi_input$log_lactate)) == 127L,
          !anyNA(mi_input[, setdiff(names(mi_input), targets)]),
          all(is.finite(na.omit(mi_input$log_lactate))))
method <- mice::make.method(mi_input)
method[] <- ""
method[targets] <- c("polr", "norm")
predictors <- mice::make.predictorMatrix(mi_input)
predictors[setdiff(rownames(predictors), targets), ] <- 0L
imp <- mice::mice(mi_input, m = 20, maxit = 10, method = method, predictorMatrix = predictors,
                  seed = 20261123, printFlag = FALSE, polr.to.loggedEvents = TRUE)
stopifnot(is.null(imp$loggedEvents))
values <- rbindlist(lapply(seq_len(imp$m), function(j) {
  completed <- mice::complete(imp, j)
  sofa <- as.numeric(as.character(completed$sofa))
  lactate <- patient$baseline_lactate_mmol_l
  missing_lactate <- is.na(lactate)
  lactate[missing_lactate] <- 2^completed$log_lactate[missing_lactate]
  stopifnot(!anyNA(sofa), all(sofa %in% na.omit(patient$baseline_sofa)),
            isTRUE(all.equal(sofa[!is.na(patient$baseline_sofa)], na.omit(patient$baseline_sofa), check.attributes = FALSE)),
            all(is.finite(lactate) & lactate > 0))
  data.table(imputation = j, stay_id = patient$stay_id,
             baseline_sofa = sofa, baseline_lactate_mmol_l = lactate,
             sofa_imputed = is.na(patient$baseline_sofa), lactate_imputed = missing_lactate)
}))
stopifnot(nrow(values) == 4540L * 20L, !anyDuplicated(values, by = c("imputation", "stay_id")))
missing_summary <- data.table(
  variable = covariates, cohort_n = nrow(patient), missing_before = c(94L, 127L),
  missing_after_each_imputation = c(sum(is.na(values$baseline_sofa)), sum(is.na(values$baseline_lactate_mmol_l))),
  min_imputed = c(min(values[sofa_imputed == TRUE, baseline_sofa]),
                  min(values[lactate_imputed == TRUE, baseline_lactate_mmol_l])),
  max_imputed = c(max(values[sofa_imputed == TRUE, baseline_sofa]),
                  max(values[lactate_imputed == TRUE, baseline_lactate_mmol_l]))
)
saveRDS(list(imp = imp, values = values, patient = patient, icu_admission_fluids = recovered),
        file.path(output, "协变量多重插补_20套.rds"), compress = "gzip")
fwrite(values, file.path(output, "插补数据_20套.csv.gz"), compress = "gzip")
fwrite(missing_summary, file.path(output, "插补核查.csv"))

workbook <- openxlsx::loadWorkbook(file.path(previous, "MIMIC_治疗异质性_数据提取.xlsx"))
heading <- openxlsx::createStyle(fontColour = "#FFFFFF", fgFill = "#244863", textDecoration = "bold")
notes <- data.table(说明 = c(
  "本次更新由 Codex 辅助整理并经 RStudio 核验。原工作簿中的时间窗与原始数据可在原工作表查阅。",
  "新取量限于 Tv 早于 ICU 入科的 223 人，液体窗为 ICU 入科（含）至入科后 24 h（不含）。绝对体积为 mL。",
  "四类沿用上一版产品和订单分类。持续输注按窗口内重叠时长分摊，分开列出可量化记录与完整窗取量。",
  "这 223 人的入科后首 24 小时窗在 Tv+24 h 地标之后结束，应结合分析时间起点使用。",
  "多重插补 20 套，每套 10 次迭代。SOFA 用比例优势模型，基线乳酸在 log2 尺度用正态回归，输出转换回 mmol/L。",
  "插补含年龄、性别、轨迹、Charlson、RRT、ICU 死亡、累计风险及原 Tv 窗内的可观测液体量和覆盖时数。",
  "插补数据按 stay_id 与原始数据连接。每套均含 4,540 人，保留原始非缺失值，并标记插补值。"
))
tables <- list(本轮说明 = notes, 入ICU后24h液体 = recovered, 首24h液体汇总 = shift_summary,
               插补核查 = missing_summary, 插补数据20套 = values)
for (sheet in names(tables)) {
  tab <- copy(tables[[sheet]])
  for (column in names(tab)[vapply(tab, inherits, logical(1), "POSIXt")]) {
    set(tab, j = column, value = format(tab[[column]], "%Y-%m-%d %H:%M:%S", tz = "UTC"))
  }
  openxlsx::addWorksheet(workbook, sheet, gridLines = FALSE)
  openxlsx::writeData(workbook, sheet, as.data.frame(tab), headerStyle = heading, withFilter = sheet != "本轮说明")
  openxlsx::freezePane(workbook, sheet, firstRow = TRUE)
  widths <- if (sheet == "本轮说明") 115 else pmin(39, pmax(13, nchar(names(tab)) + 3))
  openxlsx::setColWidths(workbook, sheet, cols = seq_along(tab), widths = widths)
  if (sheet == "本轮说明") {
    style <- openxlsx::createStyle(wrapText = TRUE, valign = "center")
    rows <- seq_len(nrow(tab)) + 1
    openxlsx::addStyle(workbook, sheet, style, rows = rows, cols = 1)
    openxlsx::setRowHeights(workbook, sheet, rows = rows, heights = 35)
  }
}
destination <- file.path(output, "MIMIC_治疗异质性_液体与插补更新.xlsx")
openxlsx::saveWorkbook(workbook, destination, overwrite = TRUE)
stopifnot(nrow(openxlsx::read.xlsx(destination, sheet = "入ICU后24h液体")) == nrow(recovered),
          nrow(openxlsx::read.xlsx(destination, sheet = "插补数据20套", cols = c(1, 2))) == nrow(values))
writeLines(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")), file.path(output, "execution.txt"))
cat("ICU fluid update and 20 imputed datasets verified.\n")
