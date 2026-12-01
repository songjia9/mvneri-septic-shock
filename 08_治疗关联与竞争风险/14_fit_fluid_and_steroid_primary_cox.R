local({
  original_directory <- getwd()
  on.exit(setwd(original_directory))
  suppressPackageStartupMessages({
    library(data.table)
    library(survival)
  })
  setDTthreads(2)
  revision <- "修改_1"
  extraction <- file.path(revision, "R1-M1_新版治疗异质性数据提取")
  input <- readRDS(file.path(extraction, "v2/private/协变量多重插补_20套.rds"))
  landmark <- fread(file.path(revision,
                              "R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"),
                    select = c("stay_id", "tv", "landmark_time", "icu_endtime", "icu_death", "trajectory_class"))
  drug_dir <- file.path("数据和代码/treatment_response_exploration_20261104/run_v0_2",
                        "steroid_confirmed_20261105", "inputs")
  drug_eligibility <- fread(file.path(drug_dir, "steroid_icu_cohort.csv"),
                           select = c("stay_id", "tv", "landmark_time", "icu_endtime", "intime",
                                      "event", "first_steroid_h", "exclusion"))
  archived_intervals <- fread(file.path(drug_dir, "steroid_icu_startstop.csv"))
  actual <- fread(file.path(extraction, "private/实际给药明细.csv"),
                  select = c("stay_id", "charttime", "before_icu_endpoint", "drug"))
  prior <- file.path(revision, "R1-M1_液体含载体液中位数重跑", "scripts")
  source(file.path(revision, "R1-M1_液体激素模型重跑/scripts/model_helpers.R"), local = TRUE)
  source(file.path(prior, "fixed_cox_imputation.R"), local = TRUE)
  source(file.path(revision, "R1-M1_新版液体激素Cox/smc_cox_imputation.R"), local = TRUE)
  setwd(file.path(revision, "R1-M1_新版液体激素Cox"))
  save_table <- function(a, name) fwrite(a, file.path("results", paste0(name, ".csv")), na = "")
  checkpoint <- function(message) {
    cat(message, "\n")
    cat(format(Sys.time()), message, "\n", file = "audit/progress.log", append = TRUE)
  }

  patients <- input$patient[, .(stay_id, tv, landmark_time, trajectory_class, age10 = age / 10,
                                gender = factor(sex), sofa = baseline_sofa,
                                log_lac = log2(baseline_lactate_mmol_l), charlson = charlson_index,
                                rrt = rrt_24h_documented, tv_ml = total_fluid_24h_ml)]
  setorder(patients, stay_id)
  stopifnot(nrow(patients) == 4540L, !anyDuplicated(patients$stay_id), !anyDuplicated(landmark$stay_id))
  landmark <- landmark[match(patients$stay_id, stay_id)]
  stopifnot(identical(landmark$stay_id, patients$stay_id), all(landmark$tv == patients$tv),
            all(landmark$landmark_time == patients$landmark_time),
            identical(landmark$trajectory_class, patients$trajectory_class))
  patients[, `:=`(icu_endtime = landmark$icu_endtime, e = as.integer(landmark$icu_death))]
  days_from <- function(x, origin) as.numeric(difftime(x, origin, units = "days"))
  patients[, t := days_from(icu_endtime, landmark_time)]
  stopifnot(sum(patients$e) == 1123L, all(patients$t > 0))

  shift <- input$icu_admission_fluids[, .(stay_id, window_end, volume_ml = total_fluid_24h_ml)]
  stopifnot(nrow(shift) == 223L, !anyDuplicated(shift$stay_id), !anyNA(shift$volume_ml),
            all(shift$stay_id %in% patients$stay_id),
            !any(shift$stay_id %in% patients[!is.na(tv_ml), stay_id]),
            sum(!is.na(patients$tv_ml)) == 4316L)
  f <- copy(patients)
  f[, `:=`(window_end = landmark_time, volume_ml = tv_ml)]
  f[shift, on = "stay_id", `:=`(window_end = i.window_end, volume_ml = i.volume_ml)]
  classes <- paste0("C", 1:6)
  f <- f[!is.na(volume_ml)]
  f[, `:=`(g = factor(trajectory_class, levels = classes), treatment = as.integer(volume_ml >= 4400),
           entry = days_from(window_end, landmark_time))]
  f_intervals <- f[, .(stay_id, tstart = entry, tstop = t, e)]
  stopifnot(nrow(f) == 4539L, sum(f$e) == 1123L, sum(f$entry > 0) == 223L,
            all(f$entry >= 0 & f$t > f$entry), all(is.finite(f$volume_ml) & f$volume_ml >= 0))
  fluid_counts <- f[, .(patients = .N, ICU_deaths = sum(e), delayed_entries = sum(entry > 0)),
                    keyby = .(class = as.character(g), high_intake = treatment)]
  stopifnot(nrow(fluid_counts) == 12L, all(fluid_counts$ICU_deaths > 0))
  save_table(fluid_counts, "fluid_counts")

  stopifnot(!anyDuplicated(drug_eligibility$stay_id))
  s <- drug_eligibility[patients, on = "stay_id"]
  stopifnot(nrow(s) == 4540L, all(s$tv == s$i.tv & s$landmark_time == s$i.landmark_time &
                                   s$icu_endtime == s$i.icu_endtime & s$event == s$e))
  save_table(s[, .(patients = .N, ICU_deaths = sum(e)), by = exclusion], "steroid_population_flow")
  s <- s[exclusion == "Eligible"]
  steroid_groups <- c("C1+C5+C6", "C2+C3+C4")
  s[, `:=`(g = factor(fifelse(trajectory_class %chin% c("C1", "C5", "C6"), steroid_groups[1], steroid_groups[2]),
                      levels = steroid_groups),
           entry_time = pmax(intime, landmark_time))]
  first <- actual[before_icu_endpoint == TRUE & drug %chin% c("Hydrocortisone", "Methylprednisolone", "Dexamethasone"),
                  .(first_iv = min(charttime)), by = stay_id]
  s[first, on = "stay_id", first_iv := i.first_iv]
  stopifnot(identical(is.na(s$first_iv), is.na(s$first_steroid_h)),
            all(abs(24 * days_from(s$first_iv, s$tv) - s$first_steroid_h) < 1e-7, na.rm = TRUE),
            all(s[!is.na(first_iv), first_iv >= tv & first_iv < tv + 48 * 3600 & first_iv < icu_endtime]))
  s[, `:=`(entry = days_from(entry_time, landmark_time), switch = days_from(first_iv, landmark_time),
           started = as.integer(!is.na(first_iv) & first_iv <= entry_time),
           later = as.integer(!is.na(first_iv) & first_iv > entry_time),
           switch_h = fcoalesce(first_steroid_h, 0))]
  s_intervals <- rbindlist(list(
    s[started == 0L, .(stay_id, tstart = entry, tstop = fcoalesce(switch, t),
                       e = fifelse(later == 1L, 0L, e), treatment = 0L)],
    s[started == 1L | later == 1L, .(stay_id, tstart = pmax(entry, switch), tstop = t, e, treatment = 1L)]
  ))
  setorder(s_intervals, stay_id, tstart)
  check <- s_intervals[, .(time_at_risk = sum(tstop - tstart), n_events = sum(e),
                            first_start = min(tstart), last_stop = max(tstop),
                            ordered = all(diff(treatment) >= 0) &&
                              all(head(tstop, -1) == tail(tstart, -1))), by = stay_id]
  check <- check[match(s$stay_id, stay_id)]
  stopifnot(nrow(s) == 2040L, sum(s$e) == 570L, sum(s$entry > 0) == 1L,
            all(s$entry >= 0 & s$t > s$entry), all(s_intervals$tstop > s_intervals$tstart),
            uniqueN(s_intervals[treatment == 1L, stay_id]) == 458L,
            sum(s_intervals[treatment == 1L, e]) == 203L,
            identical(check$stay_id, s$stay_id), check[, all(ordered)],
            all(check$n_events == s$e & check$first_start == s$entry & check$last_stop == s$t),
            all(abs(check$time_at_risk - (s$t - s$entry)) < 1e-8))
  old <- archived_intervals[stay_id %in% s$stay_id]
  setorder(old, stay_id, tstart)
  stopifnot(identical(old$stay_id, s_intervals$stay_id), identical(old$A, s_intervals$treatment),
            identical(old$e, s_intervals$e), all(abs(old$tstop - s_intervals$tstop) < 1e-8),
            sum(abs(old$tstart - s_intervals$tstart) > 1e-8) == 1L)
  by_person <- s_intervals[, .(exposed = any(treatment == 1L), exposed_deaths = sum(e[treatment == 1L]),
                               exposed_days = sum((tstop - tstart)[treatment == 1L]),
                               unexposed_days = sum((tstop - tstart)[treatment == 0L])), by = stay_id]
  by_person[s, on = "stay_id", `:=`(group = as.character(i.g), death = i.e)]
  save_table(by_person[, .(patients = .N, ICU_deaths = sum(death), exposed_patients = sum(exposed),
                            exposed_deaths = sum(exposed_deaths), exposed_person_days = sum(exposed_days),
                            unexposed_person_days = sum(unexposed_days)), by = group], "steroid_counts")

  adj <- c("age10", "gender", "sofa", "log_lac", "charlson", "rrt")
  full <- reformulate(c(adj, "g * treatment"), response = "Surv(tstart, tstop, e)")
  reduced <- reformulate(c(adj, "g", "treatment"), response = "Surv(tstart, tstop, e)")

  # In the liquid model treatment is carried by the patient. For steroids
  # it is stored on the risk interval and remains on once initiated.
  checkpoint("Fluid: fitting model-compatible imputations and Cox models")
  fluid_imputation <- impute_treatment(f, f_intervals, full, "treatment", 621820L, adj, checkpoint)
  fluid_sets <- lapply(fluid_imputation$data, function(z) to_intervals(as.data.frame(f_intervals), z))
  fluid_models <- cfits(full, fluid_sets)
  fluid_null <- cfits(reduced, fluid_sets)
  checkpoint("Corticosteroids: fitting model-compatible imputations and clustered start-stop Cox models")
  steroid_imputation <- impute_treatment(s, s_intervals, full, c("started", "later", "switch_h"), 621821L, adj, checkpoint)
  steroid_sets <- lapply(steroid_imputation$data, function(z) to_intervals(as.data.frame(s_intervals), z))
  steroid_models <- cfits(full, steroid_sets, robust = TRUE)
  steroid_null <- cfits(reduced, steroid_sets, robust = TRUE)
  stopifnot(all(vapply(steroid_models, function(a) !is.null(a$naive.var), logical(1))))
  saveRDS(list(fluid = list(imputation = fluid_imputation, intervals = f_intervals, models = fluid_models),
               steroid = list(imputation = steroid_imputation, intervals = s_intervals, models = steroid_models)),
          "private/models_and_imputations.rds", compress = "gzip")

  summarize <- function(fits, null, sets, groups, model_name, events, dof) {
    stopifnot(all(vapply(fits, function(a) a$nevent == events, logical(1))))
    effect <- rbindlist(lapply(groups, function(group) {
      design <- sets[[1]][rep(1L, 2L), , drop = FALSE]
      design$g <- factor(rep(group, 2L), levels = groups)
      design$treatment <- 0:1
      mat <- mat_fit(fits[[1]], design)
      cbind(data.table(group = group), contrast_rows(fits, rbind(mat[2, ] - mat[1, ]), events))
    }))
    interaction <- joint(fits, null, events)
    stopifnot(interaction$df1 == dof, is.finite(interaction$p), interaction$p >= 0, interaction$p <= 1,
              all(effect$lower > 0 & effect$lower <= effect$HR & effect$upper >= effect$HR))
    save_table(effect, paste0(model_name, "_effects"))
    ph <- rbindlist(lapply(seq_along(fits), function(j) {
      check <- cox.zph(fits[[j]], transform = "identity")$table
      data.table(imputation = j, term = rownames(check), chisq = check[, 1], df = check[, 2], p = check[, 3])
    }))
    save_table(ph, paste0(model_name, "_PH"))
    save_table(ph[, .(below_0_05 = sum(p < .05), median_p = median(p)),
                  by = term], paste0(model_name, "_PH_summary"))
    interaction[, model := model_name]
    interaction
  }
  fluid_int <- summarize(fluid_models, fluid_null, fluid_sets, classes, "fluid", sum(f$e), 5L)
  steroid_int <- summarize(steroid_models, steroid_null, steroid_sets, steroid_groups, "steroid", sum(s$e), 1L)
  save_table(rbind(fluid_int, steroid_int), "interactions")
  save_table(rbindlist(lapply(list(fluid = fluid_imputation, steroid = steroid_imputation), function(a) {
    data.table(n = a$n, sofa_missing = a$missing[1], lactate_missing = a$missing[2], imputations = length(a$data))
  }), idcol = "analysis"), "imputation_summary")
  writeLines(c(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")),
               "Fluid: 4,539 patients, 1,123 ICU deaths, 223 delayed entries.",
               "Corticosteroids: 2,040 patients, 570 ICU deaths, one delayed entry.",
               "Twenty Cox-compatible imputations per analysis; Rubin contrasts and global Wald D1."),
             "audit/execution.txt")
  checkpoint("Both treatment Cox models verified")
})
