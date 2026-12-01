suppressPackageStartupMessages({library(data.table); library(mice)})
root <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128"
work <- function(n) file.path(root, "private", n)
pub <- function(x, n) fwrite(x, file.path(root, "results", paste0(n, ".csv")), na = "")
rev <- "修改_1/V14_地标前协变量修正_20261128/private"
ref <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/private"
eicu <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4"
hourly <- "修改_1/R1-M2_mVNERi三库重算/private"
dose <- "修改_1/R1-M2_输注时长配对审核/private"
classes <- c("C4", "C1", "C2", "C3", "C5", "C6")
prep <- function(x, id, sex = "gender", cut = FALSE) {
  setDT(x)
  if (id != "id") x[, id := get(id)]
  if (sex != "gender") set(x,j="gender",value=x[[sex]])
  x[, `:=`(trajectory_class = factor(trajectory_class, levels = classes),
           gender = factor(gender, levels = c("F", "M")))]
  if (cut) for (v in intersect(c("age","sofa_non_cv","baseline_lactate","map_mmhg","charlson"), names(x))) {
    q <- quantile(x[[v]], c(.01,.99), na.rm = TRUE)
    set(x, j = v, value = pmax(q[1], pmin(x[[v]], q[2])))
  }
  x[, `:=`(age10 = age / 10, map10 = map_mmhg / 10)]
  if ("fluid_balance_ml" %in% names(x)) x[, fluid_l := fluid_balance_ml / 1000]
  if ("infection_site" %in% names(x)) x[, infection_site := factor(infection_site,
    levels = c("lung","abdominal","urinary","bloodstream","other","unknown"))]
  stopifnot(!anyDuplicated(x$id), !anyNA(x$trajectory_class), !anyNA(x$gender))
  x
}
terms_base <- c("age10", "gender", "sofa_non_cv", "baseline_lactate", "map10")
terms_model <- list(MIMIC = c(terms_base, "charlson", "fluid_l"),
                    eICU = c(terms_base, "charlson", "infection_site"), HiRID = terms_base)
safe_med <- function(x) if (any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
ts <- function(x) as.numeric(as.POSIXct(x, tz = "UTC", format = "%Y-%m-%d %H:%M:%OS"))

raw_m <- prep(fread(file.path(rev, "main_mimic.csv")), "stay_id")
draw_m <- lapply(1:10, function(i) prep(fread(file.path(rev, sprintf("main_mimic_imp%02d.csv", i))), "stay_id"))
b <- fread("数据和代码/sofa_correction_20261031/private/mimic_corrected_baseline_sofa.csv")
organs <- paste0("sofa_", c("resp", "coag", "liver", "cns", "renal"))
flags <- paste0(organs, "_missing")
b[, (flags) := lapply(.SD, function(z) as.integer(is.na(z))), .SDcols = organs]
stopifnot(all(raw_m$id %in% b$stay_id))
recover_e <- function(x) {
  ed <- fread(file.path(dose, "eicu_doses.csv"))
  setnames(ed, "patientunitstayid", "id")
  ed <- ed[id %in% x$id & mn < 1440]
  ed[, rawtype := fcase(conflict, "unknown", dose_status == "stop", "stop",
                       is.finite(rate_std) & rate_std > 0, "pos", default = "unknown")]
  ed <- ed[, .(type = if (uniqueN(rawtype) == 1L && all(rawtype != "pos")) first(rawtype) else
                 if (all(rawtype == "pos") && uniqueN(rate_std) == 1L) "pos" else "unknown",
               rate = if (all(rawtype == "pos") && uniqueN(rate_std) == 1L) first(rate_std) else NA_real_),
           by = .(id, channel = drug_class, mn)]
  ed <- ed[order(mn), tail(.SD, 1L), by = .(id, channel)]
  ed[, `:=`(confirmed = type == "pos" & mn + 120 >= 1440,
           equivalent = rate * fcase(channel == "PHE", .1, channel == "DOP", .01, channel == "VASO", 2.5, default = 1))]
  ed[, .(on = any(confirmed) && all(type == "stop" | confirmed),
         off = all(type == "stop"), exact_dose = sum(equivalent[confirmed])), by = id]
}
recover_h <- function(x) {
  t <- fread("数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv",
             select = c("patientid","tv_datetime"))[patientid %in% x$id]
  wt <- fread("数据和代码/hirid_q3_v1_3_parts_abc/hirid_q3_weight.csv", select = c("patientid","weight_kg"))
  t <- wt[t, on = "patientid"]
  z <- fread("数据和代码/hirid_q2_v1_3_exclude_1000462/hirid_q2_pressor_rates.csv")
  z <- t[z, on = "patientid", nomatch = 0L]
  z[, `:=`(s = ts(interval_start) - ts(tv_datetime), en = ts(interval_end) - ts(tv_datetime))]
  z <- z[s < 86400 & en >= 86400 & rate_status != "zero_dose"]
  ph <- fread(file.path(dose, "hirid_pharma.csv"))
  ph <- ph[patientid %in% x$id, .(begin = any(bitwAnd(recordstatus,4L)>0L),
          stop = any(bitwAnd(recordstatus,256L)>0L)),
          by = .(patientid, pharmaid, infusionid, tm = round(ts(givenat),4))]
  z[, key := round(ts(interval_start),4)]
  z <- ph[z, on = .(patientid, pharmaid, infusionid, tm = key)]
  setnames(z, c("begin","stop"), c("start_begin","start_stop"))
  z[, key := round(ts(interval_end),4)]
  z <- ph[z, on = .(patientid, pharmaid, infusionid, tm = key)]
  z[, positive := rate_status == "valid_positive" & en == 86400 & minutes <= 60 &
      !is.na(start_begin) & !is.na(begin) & !start_stop & !begin]
  z[, .(on = all(positive) && !anyDuplicated(paste(pharmaid,infusionid)),
        has_crossing = TRUE, exact_dose = sum(ifelse(drug == "VASO", 2.5 * rate_per_min,
                                        rate_per_min / weight_kg)[positive])), by = .(id = patientid)]
}
components <- function(d, db) {
  idfile <- switch(db, MIMIC = "MIMIC-IV", eICU = "eICU", HiRID = "HiRID")
  hpath <- if (db == "eICU") "修改_1/R1-M2_eICU_120分钟前值延续/private/eICU_hourly.csv" else
    file.path(hourly, paste0(idfile, "_hourly.csv"))
  h <- fread(hpath)[id %in% d$id]
  t12 <- fread(file.path(ref, paste0(idfile, "_LCMM_input.csv")))[t == 12L, .(id, t12_m = value)]
  n12 <- h[hour %in% 22:23, .(t12_nee = safe_med(nee_eff)), by = id]
  last <- h[hour == 23, .(id, source, stop_sec, cmo, candidate_zero, excluded_cmo,
                          excluded_death6h, terminal_direct, state, nee_on)]
  dd <- Reduce(function(a,b) merge(a,b,by="id",all.x=TRUE,sort=FALSE), list(d[,.(id)],t12,n12,last))
  dd[, stop_eligible := is.finite(stop_sec) & stop_sec < 86400 & !(terminal_direct %in% TRUE) &
     !(excluded_death6h %in% TRUE) & (is.na(cmo) | cmo >= 86400)]
  if (db == "MIMIC") {
    s <- fread(work("landmark_snapshot.csv")); setnames(s,"stay_id","id")
    dd[s, on = "id", `:=`(exact_dose = i.nee_positive,
       eligible = i.n_ambiguous == 0L & !(i.same_drug_overlap %in% TRUE))]
    dd[, drug_state := fcase(eligible & is.finite(exact_dose) & exact_dose > 0, "On",
           eligible & !is.finite(exact_dose) & stop_eligible, "Off", default = "Unknown")]
    q <- fread(work("mimic_endpoints.csv")); setnames(q,"stay_id","id")
  } else if (db == "eICU") {
    ee <- recover_e(d)
    dd[ee, on = "id", `:=`(on = i.on, off = i.off, exact_dose = i.exact_dose)]
    dd[, drug_state := fcase(source == "infusionDrug" & on %in% TRUE & is.finite(exact_dose) & exact_dose > 0, "On",
       source == "infusionDrug" & off %in% TRUE & stop_eligible, "Off", default = "Unknown")]
    q <- fread(work("eicu_endpoints.csv")); q[, tv_offset := NULL]
  } else {
    hh <- recover_h(d)
    dd[hh, on = "id", `:=`(on = i.on, has_crossing = i.has_crossing, exact_dose = i.exact_dose)]
    dd[, drug_state := fcase(on %in% TRUE & is.finite(exact_dose) & exact_dose > 0, "On",
                  !(has_crossing %in% TRUE) & stop_eligible, "Off", default = "Unknown")]
    q <- fread(work("hirid_sofa.csv"))
    labs <- fread("数据和代码/table_expansion_20261031/private/hirid_values.csv")[variable == "lactate" &
                    hour_decimal >= 0 & hour_decimal < 24 & between(value,.1,30),
                    .(lactate_24h = max(value), lactate_count = .N), by = id]
    q <- labs[q, on = "id"]
  }
  dd[, `:=`(exact_dose = fcase(drug_state == "On", exact_dose,
                       drug_state == "Off", 0, default = NA_real_),
          drug_state = factor(drug_state, levels = c("On", "Off", "Unknown")))]
  dd <- q[dd, on = "id"]
  dd[, `:=`(lm_m = log1p(t12_m), lm_nee = log1p(100 * t12_nee),
            lm_lac = log1p(lactate_24h), lm_off = as.integer(drug_state == "Off"),
            lm_off_unknown = as.integer(drug_state == "Unknown"))]
  dd[, c("t12_m", "t12_nee", "drug_state", "exact_dose", "sofa_24max", "sofa_24end", "sofa_end_gap",
          "lactate_24h", "lm_m", "lm_nee", "lm_lac", "lm_off", "lm_off_unknown", "id"), with = FALSE]
}
observed <- fread("修改_1/R1-M2_HiRID尺度与近似地标/private/post_landmark_monitoring.csv")
raw_h <- prep(fread(file.path(rev, "main_hirid.csv")), "patientid", "sex", cut = TRUE)
raw_h <- raw_h[!is.na(icu_death) & id %in% observed[!is.na(first_seconds_after_landmark), patientid]]
raw_e <- prep(fread(file.path(eicu, "eICU_landmark.csv")), "patientunitstayid", cut = TRUE)
raw_e[, `:=`(hosp_death = hospital_death, hosp_time_valid =
              !is.na(hospital_death) & hosp_time_days > 0 & hospital_time_conflict == 0)]
stopifnot(nrow(raw_m) == 4540L, nrow(raw_e) == 576L, nrow(raw_h) == 1563L,
          sum(raw_e$hosp_time_valid) == 560L)
mi_baseline <- function(x, db) {
  if (db == "MIMIC") return(draw_m)
  use <- c("trajectory_class", terms_model[[db]], "icu_death")
  if (db == "eICU") {
    x <- copy(x)
    x[, `:=`(hospital_death_for_impute = factor(fifelse(is.na(hosp_death), 0L, as.integer(hosp_death)), levels = 0:1),
             hospital_death_known = factor(as.integer(!is.na(hosp_death)), levels = 0:1))]
    use <- c(use, "icu_time_days", "hospital_death_for_impute", "hospital_death_known")
  }
  d <- as.data.frame(x[, ..use])
  # Match the archived C5 coding used inside the PMM donor fitting.
  d$trajectory_class <- relevel(d$trajectory_class, "C5")
  d$icu_death <- factor(d$icu_death, levels = 0:1)
  targets <- names(which(colSums(is.na(d)) > 0L))
  if (!length(targets)) return(rep(list(x),10L))
  method <- setNames(ifelse(names(d) %in% targets, "pmm", ""), names(d))
  predictor <- make.predictorMatrix(d); predictor[!rownames(predictor) %in% targets,] <- 0
  imp <- mice(d, m = 10L, maxit = 10L, method = method, predictorMatrix = predictor,
              seed = 20261016L, printFlag = FALSE)
  lapply(1:10, function(i) {
    z <- copy(x); z[, (targets) := as.list(complete(imp,i)[targets])]
    z
  })
}
output <- list()
requested <- commandArgs(trailingOnly=TRUE)
if (!length(requested)) requested <- names(terms_model)
for (db in requested) {
  d <- switch(db, MIMIC = raw_m, eICU = raw_e, HiRID = raw_h)
  draws <- mi_baseline(d, db)
  if (db == "MIMIC") {
    d <- merge(d,b[,c("stay_id",flags),with=FALSE],by="stay_id",sort=FALSE)
    draws <- lapply(draws, function(x) merge(x,b[,c("stay_id",flags),with=FALSE],by="stay_id",sort=FALSE))
  }
  clinical <- components(d, db)
  counts <- rbindlist(lapply(c("t12_m","t12_nee","exact_dose","sofa_24max","sofa_24end","lactate_24h"),
    function(v) data.table(variable=v, n=nrow(clinical), missing=sum(is.na(clinical[[v]])),
                  observed_median=safe_med(clinical[[v]]))), fill=TRUE)
  pub(counts,paste0(db,"_missingness"))
  pub(clinical[, .N, by=drug_state], paste0(db,"_landmark_drug_state"))
  d <- clinical[d,on="id"]
  stopifnot(nrow(d) == nrow(clinical), !anyNA(d$drug_state))
  output[[db]] <- list(raw=d, baseline=draws, covars=terms_model[[db]], new=clinical)
}
for (db in names(output)) saveRDS(output[[db]],work(paste0("prepared_",db,".rds")))
