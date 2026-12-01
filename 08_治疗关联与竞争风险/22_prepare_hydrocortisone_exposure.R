local({
  suppressPackageStartupMessages(library(data.table))
  revision <- "修改_1"
  extraction <- file.path(revision, "R1-M1_新版治疗异质性数据提取")
  analysis <- file.path(revision, "R1-M1_新版液体激素Cox")
  out <- file.path(analysis, "敏感性分析/04_氢化可的松")
  directory <- file.path("数据和代码", "treatment_response_exploration_20261104", "run_v0_2",
                         "steroid_confirmed_20261105", "inputs")
  old <- readRDS(file.path(analysis, "private/models_and_imputations.rds"))$steroid
  base <- readRDS(file.path(extraction, "v2/private/协变量多重插补_20套.rds"))$patient
  archived <- fread(file.path(directory, "steroid_icu_cohort.csv"),
                    select = c("stay_id", "tv", "landmark_time", "icu_endtime", "intime", "event",
                               "record0_24", "record24_48", "first_steroid_h", "exclusion"))
  stopifnot(!anyDuplicated(base$stay_id), !anyDuplicated(archived$stay_id))
  archived <- archived[base, on = "stay_id"]
  stopifnot(nrow(archived) == 4540L, !anyNA(archived$exclusion),
            all(archived$tv == archived$i.tv), all(archived$landmark_time == archived$i.landmark_time))
  d <- archived[exclusion == "Eligible",
                .(stay_id, tv, landmark_time, icu_endtime, entry_time = pmax(intime, landmark_time),
                  e = event, trajectory_class, record0_24, record24_48, first_steroid_h,
                  age10 = age / 10, gender = factor(sex), sofa = baseline_sofa,
                  log_lac = log2(baseline_lactate_mmol_l), charlson = charlson_index, rrt = rrt_24h_documented)]
  setorder(d, stay_id)
  original <- old$intervals[, .(entry = min(tstart), exit = max(tstop), e = sum(e)), by = stay_id]
  original <- original[match(d$stay_id, stay_id)]
  days <- function(x, origin) as.numeric(difftime(x, origin, units = "days"))
  stopifnot(nrow(d) == 2040L, sum(d$e) == 570L, identical(d$stay_id, original$stay_id),
            all(original$entry == days(d$entry_time, d$landmark_time)),
            all(original$exit == days(d$icu_endtime, d$landmark_time)), all(original$e == d$e))

  drugs <- c("Hydrocortisone", "Methylprednisolone", "Dexamethasone")
  actual <- fread(file.path(extraction, "private/实际给药明细.csv"),
                  select = c("stay_id", "emar_id", "emar_seq", "charttime", "before_icu_endpoint", "drug"))
  actual <- actual[d[, .(stay_id, tv, icu_endtime)], on = "stay_id", nomatch = 0L]
  stopifnot(all(actual$drug %chin% drugs),
            all(actual$before_icu_endpoint == (actual$charttime < actual$icu_endtime)),
            all(actual$charttime >= actual$tv & actual$charttime < actual$tv + 48 * 3600))
  actual <- actual[before_icu_endpoint == TRUE]
  first_any <- actual[, .(first_confirmed = min(charttime)), by = stay_id]
  d[first_any, on = "stay_id", first_confirmed := i.first_confirmed]
  first_h <- 24 * days(d$first_confirmed, d$tv)
  stopifnot(sum(!is.na(first_h)) == 458L, identical(is.na(first_h), is.na(d$first_steroid_h)),
            all(abs(first_h - d$first_steroid_h) < 1e-7, na.rm = TRUE))
  hc <- actual[drug == drugs[1], .(first_hc = min(charttime)), by = stay_id]
  other <- actual[drug %chin% drugs[-1], .(first_other = min(charttime)), by = stay_id]
  d[hc, on = "stay_id", first_hc := i.first_hc]
  d[other, on = "stay_id", first_other := i.first_other]
  stopifnot(nrow(hc) == 335L, nrow(other) == 139L, sum(!is.na(d$first_hc) & !is.na(d$first_other)) == 16L)

  # A previously established exposure to a different steroid cannot establish hydrocortisone status.
  candidates <- fread(file.path(directory, "steroid_administration_events.csv"),
                      select = c("stay_id", "charttime", "medication", "positive_evidence", "uncertain_exposure"))
  candidates <- candidates[d[, .(stay_id, tv, icu_endtime)], on = "stay_id", nomatch = 0L]
  candidates <- candidates[charttime >= tv & charttime < tv + 48 * 3600 & charttime <= icu_endtime &
                             (is.na(medication) | !nzchar(trimws(medication)) |
                                grepl("hydrocortis|solu.?cortef|\\bcortef\\b", medication, ignore.case = TRUE, perl = TRUE))]
  ambiguous <- candidates[uncertain_exposure == TRUE & charttime < icu_endtime,
                          .(first_unclear = min(charttime)), by = stay_id]
  tied <- candidates[charttime == icu_endtime & (positive_evidence | uncertain_exposure), unique(stay_id)]
  d[ambiguous, on = "stay_id", first_unclear := i.first_unclear]
  d[, ascertainment := fcase(
    !is.na(first_hc) & first_hc <= entry_time, "Eligible",
    !is.na(first_unclear) & (is.na(first_hc) | first_unclear < first_hc), "Unresolved hydrocortisone exposure or switch time",
    stay_id %in% tied & is.na(first_hc), "Potential hydrocortisone administration tied with endpoint",
    is.na(record0_24) | record0_24 == 0, "No eMAR in first 24 h",
    is.na(record24_48) | record24_48 == 0, "No eMAR in post-landmark ascertainment interval",
    default = "Eligible")]
  fwrite(d[, .(patients = .N, ICU_deaths = sum(e)),
           by = .(ascertainment, confirmed_hydrocortisone = !is.na(first_hc), confirmed_other_steroid = !is.na(first_other))],
         file.path(out, "results/Hydrocortisone_ascertainment.csv"))
  saveRDS(d, file.path(out, "private/Hydrocortisone_exposure_audit.rds"))
  cat("Hydrocortisone dose timing and exposure ascertainment checked.\n")
})
