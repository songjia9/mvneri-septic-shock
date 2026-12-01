local({
  original_directory <- getwd()
  on.exit(setwd(original_directory))
  suppressPackageStartupMessages({
    library(data.table)
    library(survival)
  })
  setDTthreads(2)
  revision <- "修改_1"
  root <- file.path(revision, "R1-M1_新版液体激素Cox")
  out <- file.path(root, "敏感性分析/04_氢化可的松")
  source(file.path(revision, "R1-M1_液体激素模型重跑/scripts/model_helpers.R"), local = TRUE)
  source(file.path(revision, "R1-M1_液体含载体液中位数重跑/scripts/fixed_cox_imputation.R"), local = TRUE)
  source(file.path(root, "smc_cox_imputation.R"), local = TRUE)
  setwd(out)
  save_table <- function(x, name) fwrite(x, file.path("results", paste0("Hydrocortisone_", name, ".csv")), na = "")
  checkpoint <- function(message) {
    cat(message, "\n")
    cat(format(Sys.time()), message, "\n", file = "audit/progress.log", append = TRUE)
  }

  d <- readRDS("private/Hydrocortisone_exposure_audit.rds")
  d <- d[ascertainment == "Eligible"]
  # A confirmed dose of a different steroid neither triggers the exposure nor ends follow-up.
  days <- function(x, origin) as.numeric(difftime(x, origin, units = "days"))
  groups <- c("C1+C5+C6", "C2+C3+C4")
  stopifnot(all(d$trajectory_class %chin% paste0("C", 1:6)))
  d[, `:=`(
    g = factor(fifelse(trajectory_class %chin% c("C1", "C5", "C6"), groups[1], groups[2]), levels = groups),
    entry = days(entry_time, landmark_time), t = days(icu_endtime, landmark_time), switch = days(first_hc, landmark_time),
    started = as.integer(!is.na(first_hc) & first_hc <= entry_time),
    later = as.integer(!is.na(first_hc) & first_hc > entry_time),
    switch_h = fcoalesce(24 * days(first_hc, tv), 0))]
  stopifnot(nrow(d) == 2039L, sum(d$e) == 569L, sum(d$entry > 0) == 1L,
            all(d$entry >= 0 & d$t > d$entry), sum(d$started + d$later) == 335L,
            all(d[!is.na(first_hc), first_hc >= tv & first_hc < tv + 48 * 3600 & first_hc < icu_endtime]))
  intervals <- rbindlist(list(
    d[started == 0L, .(stay_id, tstart = entry, tstop = fcoalesce(switch, t),
                       e = fifelse(later == 1L, 0L, e), treatment = 0L)],
    d[started == 1L | later == 1L, .(stay_id, tstart = pmax(entry, switch), tstop = t, e, treatment = 1L)]
  ))
  setorder(intervals, stay_id, tstart)
  check <- intervals[, .(first_start = min(tstart), last_stop = max(tstop), events = sum(e),
                         ever_hc = max(treatment), exposed_deaths = sum(e[treatment == 1L]),
                         exposed_days = sum((tstop - tstart)[treatment == 1L]),
                         unexposed_days = sum((tstop - tstart)[treatment == 0L]),
                         contiguous = all(diff(treatment) >= 0) && all(head(tstop, -1) == tail(tstart, -1))),
                     by = stay_id]
  check <- check[match(d$stay_id, stay_id)]
  stopifnot(!anyDuplicated(d$stay_id), identical(d$stay_id, check$stay_id), all(check$contiguous),
            all(intervals$tstop > intervals$tstart), all(check$events == d$e),
            all(check$first_start == d$entry & check$last_stop == d$t),
            all(check$ever_hc == d$started + d$later),
            max(abs(check$exposed_days + check$unexposed_days - (d$t - d$entry))) < 1e-8)
  d[, `:=`(exposed_deaths = check$exposed_deaths, exposed_days = check$exposed_days, unexposed_days = check$unexposed_days)]
  save_table(d[, .(patients = .N, ICU_deaths = sum(e), exposed_at_entry = sum(started),
                   first_dose_after_entry = sum(later), total_exposed = sum(started + later),
                   deaths_after_first_dose = sum(exposed_deaths), deaths_in_unexposed_state = sum(e - exposed_deaths),
                   exposed_person_days = sum(exposed_days), unexposed_person_days = sum(unexposed_days),
                   only_other_steroids = sum(!is.na(first_other) & is.na(first_hc)),
                   both_hc_and_other_steroids = sum(!is.na(first_hc) & !is.na(first_other))),
               keyby = .(group = g)], "Cox_counts")

  adj <- c("age10", "gender", "sofa", "log_lac", "charlson", "rrt")
  full <- reformulate(c(adj, "g * treatment"), response = "Surv(tstart, tstop, e)")
  reduced <- reformulate(c(adj, "g", "treatment"), response = "Surv(tstart, tstop, e)")
  checkpoint("Fitting the clustered start-stop model with hydrocortisone as the only exposure")
  imputation <- impute_treatment(d, intervals, full, c("started", "later", "switch_h"), 621824L, adj, checkpoint)
  sets <- lapply(imputation$data, function(x) to_intervals(as.data.frame(intervals), x))
  fits <- cfits(full, sets, robust = TRUE)
  null <- cfits(reduced, sets, robust = TRUE)
  events <- sum(d$e)
  stopifnot(length(fits) == 20L, all(vapply(fits, function(f) f$nevent == events && !is.null(f$naive.var), logical(1))))
  effects <- rbindlist(lapply(groups, function(group) {
    design <- sets[[1]][rep(1L, 2L), , drop = FALSE]
    design$g <- factor(rep(group, 2L), levels = groups)
    design$treatment <- 0:1
    X <- mat_fit(fits[[1]], design)
    cbind(data.table(group = group), contrast_rows(fits, rbind(X[2, ] - X[1, ]), events))
  }))
  interaction <- joint(fits, null, events)
  stopifnot(interaction$df1 == 1L, is.finite(interaction$p), interaction$p >= 0, interaction$p <= 1,
            all(effects$lower > 0 & effects$lower <= effects$HR & effects$upper >= effects$HR))
  save_table(effects, "Cox_effects")
  save_table(interaction, "Cox_interaction")
  ph <- rbindlist(lapply(seq_along(fits), function(i) {
    o <- cox.zph(fits[[i]], transform = "identity")$table
    data.table(imputation = i, term = rownames(o), chisq = o[, 1], df = o[, 2], p = o[, 3])
  }))
  save_table(ph, "Cox_PH")
  save_table(ph[, .(imputations = .N, n_p_lt_0_05 = sum(p < .05), median_p = median(p)), by = term], "Cox_PH_summary")
  save_table(data.table(n = imputation$n, sofa_missing = imputation$missing[1],
                        lactate_missing = imputation$missing[2], imputations = length(imputation$data)), "imputation_summary")
  saveRDS(list(imputation = imputation, intervals = intervals, models = fits),
          "private/Hydrocortisone_models_and_imputations.rds", compress = "gzip")
  writeLines(c(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")),
               sprintf("%s patients; %s ICU deaths; %s delayed entry.", nrow(d), events, sum(d$entry > 0)),
               "IV hydrocortisone actual administration during [Tv, Tv + 48 h), before the ICU endpoint.",
               "State changes only at first hydrocortisone administration. Other steroids do not end follow-up.",
               "Twenty Cox-compatible imputations; stay-level clustered covariance; global Wald D1."),
             "audit/execution.txt")
  checkpoint("Hydrocortisone Cox estimates, interaction, and proportional hazards checks verified")
})
