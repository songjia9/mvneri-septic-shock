suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
Sys.setenv(TZ = "UTC")

revision <- "修改_1"
output <- file.path(revision, "R1-M1_新版治疗异质性数据提取", "private")
landmark_path <- file.path(revision, "R1-M2_三库统一有效在药窗_LCMM",
                           "V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv")
treatment_path <- file.path("数据和代码", "treatment_response_exploration_20261104",
                            "run_v0_2", "steroid_confirmed_20261105", "inputs")
read_gzip <- function(path, ...) {
  fread(cmd = paste("/usr/bin/gzip -dc", shQuote(path)), ...)
}
date_cols <- c("tv", "landmark_time", "icu_endtime", "hosp_endtime")
cohort <- fread(landmark_path, select = c(
  "stay_id", "subject_id", "hadm_id", "trajectory_class", date_cols, "icu_death", "hosp_death"
))
old <- as.data.table(readRDS(file.path(revision, "R1-M1_液体协变量更新_v4",
                                      "private/R1-M1_patient_level_4547_fluid_v4.rds")))
stopifnot(!anyDuplicated(cohort$stay_id), !anyDuplicated(old$stay_id),
          nrow(cohort) == 4540, sum(cohort$icu_death) == 1123,
          sum(cohort$hosp_death) == 1366, all(cohort$trajectory_class %chin% paste0("C", 1:6)))
old <- old[match(cohort$stay_id, old$stay_id)]
stopifnot(all(cohort$stay_id == old$stay_id & cohort$subject_id == old$subject_id &
              cohort$hadm_id == old$hadm_id & cohort$tv == old$tv &
              cohort$landmark_time == old$landmark_time &
              cohort$landmark_time == cohort$tv + 24 * 3600))
cohort[, intake_start := pmax(tv, old$intime)]
stopifnot(all(cohort$icu_endtime >= cohort$landmark_time),
          all(abs(old$post24_icu_observed_hours -
                  pmax(0, as.numeric(difftime(cohort$landmark_time, cohort$intake_start,
                                             units = "hours")))) < 1e-8))

# Apply the approved carrier algorithm, including to the documented ICU portions
# of windows beginning before ICU admission.
carrier <- read_gzip(file.path(revision, "R1-M1_液体与协变量提取",
                              "private/source/inputevents.csv.gz"))
carrier[, source_row := .I]
clean_fields <- c("ordercategoryname", "ordercategorydescription",
                  "ordercomponenttypedescription", "statusdescription", "amountuom", "label")
for (field in clean_fields) {
  set(carrier, j = field, value = fcoalesce(trimws(carrier[[field]]), ""))
}
carrier <- carrier[stay_id %in% cohort$stay_id &
                   ordercomponenttypedescription == "Mixed solution" &
                   substr(ordercategoryname, 1L, 2L) %chin% c("01", "08", "10") &
                   !grepl("rewritten|cancel|not given|not started|error",
                          statusdescription, ignore.case = TRUE)]
stopifnot(all(carrier$itemid %in% c(225158L, 220949L, 225943L, 225944L, 228140L, 226089L)))
record_key <- c("stay_id", "itemid", "orderid", "linkorderid", "starttime", "endtime", "amount",
                "amountuom", "rate", "rateuom", "ordercategoryname", "ordercomponenttypedescription",
                "statusdescription")
carrier <- unique(carrier, by = record_key)
carrier[cohort, on = "stay_id", `:=`(lo = as.numeric(i.intake_start), hi = as.numeric(i.landmark_time))]
carrier[, `:=`(s = as.numeric(starttime), t = as.numeric(endtime),
               amount_ml = fcase(tolower(amountuom) == "ml", amount,
                                 tolower(amountuom) == "l", 1000 * amount))]
carrier[, duration := t - s]
carrier[, `:=`(point = ordercategorydescription == "Bolus" & between(duration, 0, 60),
               overlap = pmax(0, pmin(t, hi) - pmax(s, lo)))]
carrier <- carrier[(overlap > 0 & !point) | (s >= lo & s < hi & (point | duration <= 0))]
carrier[, valid := is.finite(amount_ml) & amount_ml >= 0 &
                   (amount_ml == 0 | point | duration > 0)]
carrier[, ml := fifelse(valid, amount_ml * fifelse(point, 1, overlap / pmax(duration, 1)), NA_real_)]
stopifnot(all(carrier[valid == TRUE, ml >= 0 & ml <= amount_ml + 1e-7]))
ledger <- read_gzip(file.path(revision, "R1-M1_首24h补液及输血_v2",
                             "private/post24_candidate_ledger_v2.csv.gz"),
                    select = c("stay_id", "source_row", "product", "status"))
stopifnot(!any(carrier$source_row %in% ledger[status == "included", source_row]))
carrier_totals <- carrier[, .(recorded = sum(ml, na.rm = TRUE), invalid = sum(!valid)), by = stay_id]
check <- as.data.table(readRDS(file.path(revision, "R1-M1_液体含载体液中位数重跑",
                                        "private/volume_including_carrier.rds")))
check <- check[stay_id %in% cohort$stay_id]
stopifnot(nrow(check) == sum(old$post24_fluid_coverage == "recorded_full_window"),
          all(abs(check$carrier_ml - carrier_totals$recorded[match(check$stay_id, carrier_totals$stay_id)]) < 1e-7),
          all(check$unresolved_carrier_records == carrier_totals$invalid[match(check$stay_id, carrier_totals$stay_id)]))

patient <- cohort[, .(stay_id, subject_id, hadm_id, trajectory_class, tv, landmark_time)]
patient[, `:=`(
  age = old$age, sex = old$gender, baseline_sofa = old$baseline_sofa,
  baseline_lactate_mmol_l = old$baseline_lactate, charlson_index = old$charlson,
  rrt_24h_documented = as.integer(old$rrt_24h_observed), rrt_record_status = old$rrt_24h_timing,
  fluid_hours_observed = old$post24_icu_observed_hours, fluid_coverage = old$post24_fluid_coverage,
  crystalloid_recorded_ml = old$post24_crystalloid_recorded_ml,
  colloid_recorded_ml = old$post24_colloid_recorded_ml,
  blood_product_recorded_ml = old$post24_blood_products_recorded_ml,
  albumin_recorded_ml = old$post24_albumin_recorded_ml,
  red_cell_recorded_ml = old$post24_red_cells_recorded_ml,
  plasma_recorded_ml = old$post24_plasma_recorded_ml,
  platelet_recorded_ml = old$post24_platelets_recorded_ml,
  cryoprecipitate_recorded_ml = old$post24_cryoprecipitate_recorded_ml,
  cell_saver_recorded_ml = old$post24_cell_saver_recorded_ml,
  ivig_recorded_ml = old$post24_ivig_recorded_ml
)]
patient[, `:=`(carrier_recorded_ml = 0, carrier_unquantified_records = 0L)]
patient[carrier_totals, on = "stay_id",
        `:=`(carrier_recorded_ml = i.recorded, carrier_unquantified_records = i.invalid)]
fluid_types <- c("crystalloid", "colloid", "blood_product", "carrier")
bad_fluid <- ledger[stay_id %in% patient$stay_id &
                    status == "candidate_without_quantifiable_volume_or_time" & product != "factor_viia"]
bad_fluid[, group := fifelse(product %chin% c("colloid", "crystalloid"), product, "blood_product")]
for (type in fluid_types) {
  recorded <- patient[[paste0(type, "_recorded_ml")]]
  incomplete <- patient$fluid_hours_observed < 24 | old$post24_any_icu_input_records == 0
  unquantified <- if (type == "carrier") {
    patient$carrier_unquantified_records > 0
  } else {
    patient$stay_id %in% bad_fluid[group == type, stay_id]
  }
  patient[, (paste0(type, "_24h_ml")) := fifelse(incomplete | unquantified, NA_real_, recorded)]
}
complete_liquid <- paste0(fluid_types, "_24h_ml")
patient[, total_fluid_24h_ml := rowSums(.SD), .SDcols = complete_liquid]
volume_lookup <- patient$total_fluid_24h_ml[match(check$stay_id, patient$stay_id)]
stopifnot(isTRUE(all.equal(volume_lookup, check$including_carrier_ml, tolerance = 1e-8)))

# Use the adjudicated positive eMAR events in the hospitalization. Keep a
# separate flag for administrations occurring before the index ICU endpoint.
events <- fread(file.path(treatment_path, "steroid_administration_events.csv"))
event_key <- c("stay_id", "emar_id", "emar_seq")
stopifnot(!anyDuplicated(events[, ..event_key]))
events <- events[cohort[, .(stay_id, tv_new = tv, icu_endtime, hosp_endtime)], on = "stay_id", nomatch = 0]
stopifnot(all(abs(events$hours_from_tv -
                  as.numeric(difftime(events$charttime, events$tv_new, units = "hours"))) < 1e-8))
drug_labels <- c("Hydrocortisone", "Methylprednisolone", "Dexamethasone")
identify_drug <- function(label) {
  fcase(grepl("hydrocortis|solu.?cortef", label, ignore.case = TRUE), drug_labels[1],
        grepl("methylprednis|solu.?medrol", label, ignore.case = TRUE), drug_labels[2],
        grepl("dexameth|decadron", label, ignore.case = TRUE), drug_labels[3])
}
events <- events[charttime >= tv_new & charttime < tv_new + 48 * 3600 & charttime < hosp_endtime]
events[, drug := identify_drug(medication)]
# Unlabelled eMAR headers can be identified from the positive IV detail for the
# same event. Use only a unique target drug supported by that detail.
unknown_header <- events[positive_evidence == TRUE & is.na(drug), ..event_key]
details <- read_gzip(file.path(treatment_path, "raw_administration_details.csv.gz"),
                     na.strings = c("", "NA"),
                     select = c(event_key, "route", "pharmacy_route", "pharmacy_hadm", "target_hadm",
                                "prescription_routes", "dose_given", "pharmacy_medication",
                                "product_description", "product_description_other"))
details <- details[unknown_header, on = event_key, nomatch = 0]
details[, `:=`(
  pharmacy_iv = fifelse(pharmacy_hadm == target_hadm, toupper(trimws(pharmacy_route)), NA_character_),
  prescription_iv = toupper(trimws(prescription_routes))
)]
details[, resolved_route := fcoalesce(toupper(trimws(route)), pharmacy_iv,
                                      fifelse(!grepl(";", prescription_iv), prescription_iv, NA_character_))]
iv_routes <- c("IV", "IV DRIP", "IV BOLUS", "INTRAVENOUS", "INTRAVENOUS INFUSION", "IV PUSH")
detail_drugs <- details[resolved_route %chin% iv_routes & suppressWarnings(as.numeric(dose_given)) > 0,
                        .(drug = identify_drug(paste(product_description, product_description_other,
                                                     pharmacy_medication))),
                        by = event_key]
detail_drugs <- unique(detail_drugs[!is.na(drug)])
stopifnot(!anyDuplicated(detail_drugs[, ..event_key]))
events[detail_drugs, on = event_key, drug := i.drug]
given <- events[positive_evidence == TRUE & !is.na(drug),
                .(stay_id, emar_id, emar_seq, drug, charttime, hours_after_tv = hours_from_tv,
                  before_icu_endpoint = charttime < icu_endtime, route = route_values,
                  route_source, recorded_doses)]
stopifnot(all(given$hours_after_tv >= 0 & given$hours_after_tv < 48))
setorder(given, stay_id, charttime, drug)
recipient <- given[, .(first_iv_steroid_time = min(charttime), first_iv_steroid_hours_after_tv = min(hours_after_tv),
                       administrations = .N,
                       administrations_before_icu_endpoint = sum(before_icu_endpoint),
                       hydrocortisone = any(drug == drug_labels[1]),
                       methylprednisolone = any(drug == drug_labels[2]),
                       dexamethasone = any(drug == drug_labels[3]),
                       hydrocortisone_before_icu_endpoint = any(drug == drug_labels[1] & before_icu_endpoint),
                       methylprednisolone_before_icu_endpoint = any(drug == drug_labels[2] & before_icu_endpoint),
                       dexamethasone_before_icu_endpoint = any(drug == drug_labels[3] & before_icu_endpoint)),
                   by = stay_id]
recipient <- patient[, .(stay_id, subject_id, hadm_id, trajectory_class, tv)][recipient, on = "stay_id"]
patient[, `:=`(steroid_iv_confirmed_48h = fifelse(stay_id %in% recipient$stay_id, 1L, NA_integer_),
               steroid_iv_confirmed_before_icu_endpoint =
                 fifelse(stay_id %in% given[before_icu_endpoint == TRUE, stay_id], 1L, NA_integer_))]

missing <- rbindlist(lapply(c("age", "sex", "baseline_sofa", "baseline_lactate_mmol_l",
                             "charlson_index", "rrt_24h_documented"), function(var) {
  n_missing <- sum(is.na(patient[[var]]) | trimws(as.character(patient[[var]])) == "")
  data.table(variable = var, n = nrow(patient), observed = nrow(patient) - n_missing,
             missing = n_missing, missing_pct = round(100 * n_missing / nrow(patient), 2))
}))
fluid_summary <- rbindlist(lapply(c(complete_liquid, "total_fluid_24h_ml"), function(var) {
  v <- patient[[var]]
  q <- quantile(v, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  data.table(variable = var, observed = sum(!is.na(v)), missing = sum(is.na(v)),
             positive = sum(v > 0, na.rm = TRUE), p25_ml = q[1], median_ml = q[2], p75_ml = q[3])
}))
steroid_summary <- rbindlist(lapply(c("Any of three", drug_labels), function(label) {
  d <- if (label == "Any of three") given else given[drug == label]
  data.table(drug = label, confirmed_recipients = uniqueN(d$stay_id),
             confirmed_before_icu_endpoint = uniqueN(d[before_icu_endpoint == TRUE, stay_id]))
}))
rrt_summary <- patient[, .(n = .N), by = .(rrt_24h_documented, rrt_record_status)]
drug_columns <- tolower(drug_labels)
multi_drug <- sum(rowSums(recipient[, ..drug_columns]) > 1)
steroid_by_class <- patient[, .(landmark_n = .N), by = trajectory_class]
counts_by_class <- recipient[, .(confirmed_recipients = .N, hydrocortisone = sum(hydrocortisone),
                                  methylprednisolone = sum(methylprednisolone), dexamethasone = sum(dexamethasone),
                                  confirmed_before_icu_endpoint = sum(administrations_before_icu_endpoint > 0)),
                             by = trajectory_class]
steroid_by_class <- counts_by_class[steroid_by_class, on = "trajectory_class"]
steroid_count_fields <- setdiff(names(counts_by_class), "trajectory_class")
for (field in steroid_count_fields) {
  set(steroid_by_class, j = field, value = fcoalesce(steroid_by_class[[field]], 0L))
}
setcolorder(steroid_by_class, c("trajectory_class", "landmark_n", steroid_count_fields))
setorder(steroid_by_class, trajectory_class)
quality <- data.table(
  item = c("24 h landmark cohort", "ICU deaths", "Hospital deaths",
           "Partial ICU fluid window", "Unquantifiable carrier recorded", "Recipients with >1 target steroid"),
  n = c(nrow(patient), sum(cohort$icu_death), sum(cohort$hosp_death),
        sum(patient$fluid_hours_observed < 24), sum(patient$carrier_unquantified_records > 0),
        multi_drug)
)
notes <- data.table(说明 = c(
  "范围为新版 MIMIC-IV Tv+24 h 地标队列，4,540 例。轨迹标签取自新版六类模型。",
  "液体按 Tv 至 Tv+24 h（包含起点，不含终点）累计，体积为绝对 mL。按期间重叠时长分摊持续输注。",
  "胶体含白蛋白；血液制品含红细胞、血浆、血小板、冷沉淀、回收血和可量化的静脉免疫球蛋白。",
  "总量包含药物载体液。肠外营养不纳入。原归档中明确识别的非药物晶体、胶体和血液制品与载体液分别计量。",
  "recorded_ml 是档案中可量化的已记录体积；0 表示该类无可量化入量。albumin、red_cell 等是分类明细，已包含在所属类别中。",
  "若 Tv 早于 ICU 入科，保留可观测的 ICU 时段入量，完整 24 h 体积留空。有单类记录无法量化时，该类及合计留空。",
  "基线乳酸为 Tv 前后 6 h 的最高值。协变量缺失按插补前数据统计。",
  "首 24 h RRT 按同期 ICU 操作或活动状态记录编码，1 为有活动记录，0 为无明确活动记录。状态明细单列。",
  "激素按 Tv 至 Tv+48 h（包含起点，不含终点）且住院结束前的实际静脉给药记录筛选。另标记 ICU 随访结束前给药。",
  "仅纳入确认给药途径和正剂量的氢化可的松、甲泼尼龙、地塞米松。盲法试验药和不明确记录不计为已确认暴露。",
  "主表激素字段 1 代表确认给药，空白代表没有核实到给药。每药人数可重叠。该名册用于提取，后续建模的暴露可判定性需独立核查。",
  "来源为 MIMIC-IV 3.1 上轮归档的 inputevents、协变量和已审核 eMAR 记录。归档键与新版队列逐例核对。整理与核查由 Codex 辅助完成。"
))
tables <- list(口径说明 = notes, 患者级数据 = patient, 协变量缺失 = missing,
               液体汇总 = fluid_summary, 激素汇总 = steroid_summary, 激素分轨迹 = steroid_by_class, 激素患者 = recipient,
               实际给药明细 = given, RRT记录核查 = rrt_summary, 队列核查 = quality)
for (name in names(tables)) {
  fwrite(tables[[name]], file.path(output, paste0(name, ".csv")), na = "")
}

workbook <- openxlsx::createWorkbook()
heading <- openxlsx::createStyle(fontColour = "#FFFFFF", fgFill = "#244863", textDecoration = "bold")
openxlsx::modifyBaseFont(workbook, fontSize = 10)
for (name in names(tables)) {
  tbl <- copy(tables[[name]])
  for (field in names(tbl)[vapply(tbl, inherits, logical(1), "POSIXt")]) {
    set(tbl, j = field, value = format(tbl[[field]], "%Y-%m-%d %H:%M:%S", tz = "UTC"))
  }
  openxlsx::addWorksheet(workbook, name, gridLines = FALSE)
  openxlsx::writeData(workbook, name, as.data.frame(tbl), headerStyle = heading,
                      withFilter = name != "口径说明")
  openxlsx::freezePane(workbook, name, firstRow = TRUE)
  widths <- if (name == "口径说明") 115 else pmin(45, pmax(13, nchar(names(tbl)) + 3))
  openxlsx::setColWidths(workbook, name, cols = seq_along(tbl), widths = widths)
  if (name == "口径说明") {
    wrap <- openxlsx::createStyle(wrapText = TRUE, valign = "center")
    openxlsx::addStyle(workbook, name, wrap, cols = 1, rows = seq_len(nrow(tbl)) + 1)
    openxlsx::setRowHeights(workbook, name, rows = seq_len(nrow(tbl)) + 1, heights = 35)
  }
}
destination <- file.path(output, "MIMIC_治疗异质性_数据提取.xlsx")
openxlsx::saveWorkbook(workbook, destination, overwrite = TRUE)
stopifnot(identical(openxlsx::getSheetNames(destination), names(tables)),
          nrow(openxlsx::read.xlsx(destination, sheet = "患者级数据")) == nrow(patient),
          nrow(openxlsx::read.xlsx(destination, sheet = "激素患者")) == nrow(recipient))
writeLines(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")), file.path(output, "execution.txt"))
cat("治疗暴露与协变量提取完成。\n")
