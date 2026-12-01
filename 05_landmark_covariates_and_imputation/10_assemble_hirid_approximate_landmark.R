local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages({library(data.table); library(mice)})
  setDTthreads(2L)
  model <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  figures <- file.path(model, "V8对齐图表")
  out <- "修改_1/R1-M2_HiRID尺度与近似地标"
  save_csv <- function(data, label) fwrite(data, file.path(out, "results", paste0(label, ".csv")), na = "")
  pub <- save_csv
  code <- readLines(file.path(figures, "scripts/Figure_4_models.R"))
  start <- which(startsWith(code, "  levels4 <-"))
  end <- which(startsWith(code, "  f_m <-"))
  stopifnot(length(start) == 1L, length(end) == 1L, start < end)
  eval(parse(text = code[start:(end - 1L)]), envir = environment())
  raw <- fread(file.path(figures, "private/Figure_3_4/HiRID_trajectory.csv"), data.table = FALSE)
  data <- prep(clip(raw, numeric_core, "HiRID"), "sex")
  monitor <- fread(file.path(out, "private/post_landmark_monitoring.csv"))
  earlier <- fread("修改_1/R1-M2_返修预后与增量验证/private/HiRID_landmark_documentation.csv")
  documented <- monitor[first_seconds_after_landmark < 3600]
  stopifnot(nrow(raw) == 1877L, !anyDuplicated(raw$patientid), nrow(monitor) == 1598L,
            !anyDuplicated(monitor$patientid), all(monitor$patientid %in% raw$patientid),
            all(monitor$first_seconds_after_landmark >= 0), setequal(earlier$patientid, documented$patientid),
            all(abs(earlier$second_after_landmark - documented$first_seconds_after_landmark[match(earlier$patientid, documented$patientid)]) < 1e-8))
  data$first_seconds_after_landmark <- monitor$first_seconds_after_landmark[match(data$patientid, monitor$patientid)]
  known <- !is.na(data$icu_death)
  retained <- list(full = rep(TRUE, nrow(data)), anytime = !is.na(data$first_seconds_after_landmark),
                   within_1h = !is.na(data$first_seconds_after_landmark) & data$first_seconds_after_landmark < 3600)
  stopifnot(identical(retained$within_1h, data$patientid %in% documented$patientid))
  cohorts <- lapply(retained, function(flag) data[flag & known, , drop = FALSE])
  stopifnot(all(lengths(lapply(cohorts, `[[`, "icu_death")) == c(1842L, 1563L, 1543L)),
            all(vapply(cohorts, function(x) sum(x$icu_death), numeric(1)) == c(349, 281, 281)))

  summarized <- rbindlist(lapply(names(retained), function(cohort) {
    x <- as.data.table(data[retained[[cohort]], ])
    d <- x[, .(n_trajectory = .N, n = sum(!is.na(icu_death)), events = sum(icu_death, na.rm = TRUE),
               sofa_missing = sum(!is.na(icu_death) & is.na(sofa_non_cv))), by = trajectory_class]
    setnames(d, "trajectory_class", "class")
    d[, `:=`(cohort = cohort, risk = events / n)]
    d[, c("lower", "upper") := {
      bounds <- prop.test(events, n, correct = FALSE)$conf.int
      .(bounds[1], bounds[2])
    }, by = class]
    d
  }))
  summarized[, class := as.character(class)]
  save_csv(summarized, "HiRID_mortality_by_class")
  save_csv(summarized[, .(trajectory = sum(n_trajectory), known = sum(n), deaths = sum(events), sofa_missing = sum(sofa_missing)), by = cohort],
           "HiRID_cohort_flow")
  vars <- c("trajectory_class", "age10", "sex", "sofa_non_cv", "baseline_lactate", "map10", "icu_death")
  effects <- rbindlist(lapply(names(cohorts), function(cohort) {
    d <- cohorts[[cohort]]
    imputation_data <- d[vars]
    imputation_data$trajectory_class <- relevel(imputation_data$trajectory_class, ref = "C5")
    completed <- lapply(impute_pmm(imputation_data, "sofa_non_cv", 20261016L, paste0("HiRID_", cohort))$draws, function(draw) {
      draw$trajectory_class <- factor(draw$trajectory_class, levels = levels4)
      draw
    })
    one <- fit_model(list(d), "icu_death", "trajectory_class", "HiRID", "icu", "Model1", FALSE)
    two <- fit_model(completed, "icu_death", sub("gender", "sex", covars), "HiRID", "icu", "Model2", FALSE)
    rbind(one, two)[, cohort := cohort]
  }))
  # Compare the reproduced full cohort with the archived models before releasing new estimates.
  existing <- fread(file.path(figures, "audit/Figure_4_OR_values_C4.csv"))[grepl("^HiRID", database) & model %in% c("Model1", "Model2")]
  comp <- existing[effects[cohort == "full"], on = .(class, model)]
  stopifnot(nrow(effects) == 30L, nrow(comp) == 10L, !anyDuplicated(effects, by = c("cohort", "model", "class")),
            all(abs(comp$OR - comp$i.OR) < 1e-10), all(abs(comp$lower - comp$i.lower) < 1e-10),
            all(abs(comp$upper - comp$i.upper) < 1e-10), all(effects$lower < effects$OR & effects$OR < effects$upper))
  save_csv(effects, "HiRID_Logistic_C4")

  curve <- fread(file.path(figures, "audit/HiRID_Figure7A_B_curves.csv"))
  p <- fread(file.path(model, "private/HiRID_posterior.csv"), select = c("id", "display"))
  series <- fread(file.path(model, "private/HiRID_LCMM_input.csv"), select = c("id", "t", "value"))
  frozen_group <- p[series, on = "id", nomatch = 0L][, .(observed_frozen = median(value), observed_n = .N),
                                                   by = .(cl = paste0("C", display), t)]
  curve <- curve[frozen_group, on = .(cl, t)]
  stopifnot(nrow(p) == 1877L, nrow(curve) == 72L, sum(curve$observed_n) == nrow(series), all(is.finite(curve$frozen)))
  curve[, `:=`(predicted_frozen = 10^frozen - .1, offset_log10 = recalibrated - frozen)]
  curve[, observed_to_predicted := observed_frozen / predicted_frozen]
  class_scale <- curve[, .(median_observed_to_predicted = median(observed_to_predicted),
                           intercept_shift_log10 = mean(offset_log10), multiplier_plus_0_1 = 10^mean(offset_log10),
                           observed_24h_log_mean = mean(log10(observed_frozen + .1)), frozen_24h_log_mean = mean(frozen)), by = cl]
  rank <- curve[, .(rho = cor(observed_frozen, predicted_frozen, method = "spearman")), by = t]
  rec <- fread(file.path(figures, "audit/HiRID_Figure7_recalibration_checks.csv"))
  save_csv(curve[, .(cl, t, observed_n, observed_frozen, predicted_frozen, observed_to_predicted, offset_log10)], "HiRID_scale_by_window")
  save_csv(class_scale, "HiRID_scale_by_class")
  save_csv(data.table(class_windows = nrow(curve), observed_above = sum(curve$observed_to_predicted > 1),
                      median_ratio = median(curve$observed_to_predicted),
                      mean_level_rank_correlation = cor(class_scale$observed_24h_log_mean, class_scale$frozen_24h_log_mean, method = "spearman"),
                      window_rank_min = min(rank$rho), window_rank_max = max(rank$rho),
                      changed_class = rec$changed_class, cohort = rec$n), "HiRID_scale_checks")
  cat("HiRID manuscript revision analyses complete in RStudio\n")
})
