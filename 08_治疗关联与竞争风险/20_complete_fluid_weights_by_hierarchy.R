local({
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(2)
  root <- "修改_1/R1-M1_新版液体激素Cox/敏感性分析"
  out <- normalizePath(file.path(root, "02_液体体重标准化"))
  weights <- fread(file.path(root, "01_ICU入科体重/private/ICU_admission_weight.csv"))
  stopifnot(nrow(weights) == 4539L, !anyDuplicated(weights$stay_id),
            sum(!is.na(weights$admission_weight_kg)) == 4384L)
  missing <- weights[is.na(admission_weight_kg), .(stay_id, subject_id, hadm_id, intime, outtime, weight_status)]
  outside <- missing[weight_status == "Admission record only outside the time window", stay_id]
  supplement <- missing[!stay_id %in% outside, stay_id]
  stopifnot(length(outside) == 148L, length(supplement) == 7L)
  missing[, need_fallback := as.integer(stay_id %in% supplement)]

  tmp <- function(extension) tempfile(tmpdir = file.path(out, "private"), fileext = extension)
  people_file <- tmp(".csv")
  query_file <- tmp(".sql")
  events_file <- tmp(".csv")
  on.exit(unlink(c(people_file, query_file, events_file)))
  fwrite(missing[, .(stay_id, subject_id, hadm_id, intime, outtime, need_fallback)],
         people_file, dateTimeAs = "write.csv")
  q <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
  writeLines(c(".bail on", "SET threads=4;",
    sprintf("CREATE TEMP TABLE study AS FROM read_csv_auto(%s);", q(people_file)),
    sprintf(paste0(
      "COPY (",
      " SELECT w.stay_id, 'ICU chart' AS origin, c.itemid, c.charttime::VARCHAR AS recorded,",
      " c.storetime::VARCHAR AS stored, c.valuenum::DOUBLE AS original_value, c.valueuom AS original_unit",
      " FROM study w JOIN mimiciv_icu.chartevents c USING (stay_id,subject_id,hadm_id)",
      " WHERE c.itemid IN (226512,226531) OR (w.need_fallback=1 AND c.itemid=224639)",
      " UNION ALL SELECT w.stay_id,'ICU dosing weight',NULL,e.starttime::VARCHAR,e.storetime::VARCHAR,",
      " e.patientweight::DOUBLE,'kg' FROM study w JOIN mimiciv_icu.inputevents e USING (stay_id,subject_id,hadm_id)",
      " WHERE w.need_fallback=1 AND e.starttime BETWEEN w.intime::TIMESTAMP-INTERVAL '2 HOURS'",
      " AND LEAST(w.intime::TIMESTAMP+INTERVAL '24 HOURS',w.outtime::TIMESTAMP)",
      " AND NOT regexp_matches(lower(coalesce(e.statusdescription,'')), 'rewritten|cancel|not given|not started|error')",
      " AND e.patientweight BETWEEN 20 AND 300",
      " UNION ALL SELECT w.stay_id,'Pre-ICU OMR weight',NULL,o.chartdate::VARCHAR,NULL,",
      " try_cast(o.result_value AS DOUBLE),'lb' FROM study w JOIN mimiciv_hosp.omr o USING (subject_id)",
      " WHERE w.need_fallback=1 AND o.result_name='Weight (Lbs)'",
      " AND o.chartdate BETWEEN w.intime::DATE-30 AND w.intime::DATE-1",
      ") TO %s (HEADER);"), q(events_file))), query_file)
  db <- "/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db"
  stopifnot(file.exists(db),
            system2("/opt/homebrew/bin/duckdb", c("-readonly", shQuote(db), "-f", shQuote(query_file))) == 0L)
  events <- unique(fread(events_file, colClasses = c(recorded = "character", stored = "character")))
  events[missing, on = "stay_id", `:=`(intime = i.intime, outtime = i.outtime)]
  events[, `:=`(charttime = as.POSIXct(recorded, format = "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                unit = fcoalesce(tolower(trimws(original_unit)), ""))]
  events[, `:=`(hours = as.numeric(difftime(charttime, intime, units = "hours")),
                kg = fcase(
                  (itemid %in% c(226512L, 224639L) & unit %chin% c("kg", "kgs", "kilogram", "kilograms", "", "none")) |
                    origin == "ICU dosing weight", original_value,
                  (itemid %in% 226531L & unit %chin% c("lb", "lbs", "lbs.", "pound", "pounds", "", "none")) |
                    origin == "Pre-ICU OMR weight", original_value * 0.45359237))]
  events <- events[is.finite(kg) & between(kg, 20, 300)]
  admissions <- events[stay_id %in% outside & itemid %in% c(226512L, 226531L) & charttime <= outtime &
                         (hours < -2 | hours > 24)]
  admissions[, `:=`(distance = abs(hours), last_stored = -as.numeric(as.POSIXct(stored, tz = "UTC")))]
  setorder(admissions, stay_id, distance, itemid, charttime, last_stored, kg, na.last = TRUE)
  admissions <- admissions[!duplicated(stay_id)]
  stopifnot(setequal(admissions$stay_id, outside))
  admissions[, origin := "Admission weight outside original time window"]

  daily <- events[stay_id %in% supplement & itemid %in% 224639L & between(hours, -2, 24) & charttime <= outtime]
  daily[, distance := abs(hours)]
  setorder(daily, stay_id, distance, charttime, -stored)
  daily <- daily[!duplicated(stay_id)]
  daily[, origin := "ICU daily weight near admission"]
  doses <- events[stay_id %in% setdiff(supplement, daily$stay_id) & origin == "ICU dosing weight"]
  stopifnot(all(doses[, .(stable = uniqueN(kg) == 1L), by = stay_id]$stable))
  setorder(doses, stay_id, charttime, -stored)
  doses <- doses[!duplicated(stay_id)]
  omr <- events[stay_id %in% setdiff(supplement, c(daily$stay_id, doses$stay_id)) & origin == "Pre-ICU OMR weight"]
  setorder(omr, stay_id, -recorded)
  omr <- omr[!duplicated(stay_id)]
  added <- rbindlist(list(admissions, daily, doses, omr), use.names = TRUE, fill = TRUE)
  stopifnot(!anyDuplicated(added$stay_id), setequal(added$stay_id, missing$stay_id))
  weights[, `:=`(weight_used_kg = admission_weight_kg,
                 weight_used_source = fifelse(!is.na(admission_weight_kg), "Admission weight in original window", NA_character_),
                 recorded_timestamp = format(admission_weight_charttime, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                 weight_used_charttime = admission_weight_charttime,
                 weight_value_as_recorded = original_value, weight_unit_as_recorded = original_unit)]
  weights[added, on = "stay_id", `:=`(weight_used_kg = i.kg, weight_used_source = i.origin,
                                      recorded_timestamp = i.recorded, weight_used_charttime = i.charttime,
                                      weight_value_as_recorded = i.original_value, weight_unit_as_recorded = i.original_unit)]
  stopifnot(!anyNA(weights$weight_used_kg), all(between(weights$weight_used_kg, 20, 300)),
            all(weights[!is.na(admission_weight_kg), weight_used_kg == admission_weight_kg]))
  analytic <- weights[, .(stay_id, trajectory_class, icu_admission = intime, weight_used_kg, weight_used_source,
                           weight_used_charttime, recorded_timestamp, weight_value_as_recorded, weight_unit_as_recorded)]
  summary <- analytic[, .(patients = .N, median_kg = median(weight_used_kg)), by = weight_used_source]
  fwrite(analytic, file.path(out, "private/weight_completed_4539.csv"))
  fwrite(summary, file.path(out, "results/weight_sources.csv"))
  fwrite(added[, .(n = .N, min_hours_from_icu = if (all(is.na(hours))) NA_real_ else min(hours),
                   max_hours_from_icu = if (all(is.na(hours))) NA_real_ else max(hours),
                   date_only_days_before = if (origin[1] == "Pre-ICU OMR weight") {
                     as.numeric(as.Date(intime) - as.Date(recorded))
                   } else NA_real_), by = origin], file.path(out, "results/supplement_weight_timing.csv"))
  cat("Weight records reconciled for 4,539 patients; values are in kg.\n")
})
