# Run in RStudio from the project root. Invoke run_landmark_refit("main"), etc.
run_landmark_refit <- function(variant) {
  stopifnot(Sys.getenv("RSTUDIO") == "1", variant %in% c("old", "main", "strict", "culture", "hirid"))
  suppressPackageStartupMessages({library(data.table); library(mice); library(survival)})
  setDTthreads(2L)
  dir <- "修改_1/V14_地标前协变量修正_20261128"
  archive <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
  original <- file.path(archive, "private/Figure_3_4")
  pub <- function(x, label) fwrite(x, file.path(dir, "results", paste0(label, ".csv")), na = "")

  # Use the same preprocessing, Rubin pooling, and Firth profile implementation.
  sys.source("修改_1/R1-M2_C4参照与构念核查/scripts/refit_firth_helpers.R", envir = environment())
  take <- function(path, start, end) {
    lines <- readLines(path, warn = FALSE)
    first <- which(startsWith(lines, start))
    last <- which(startsWith(lines, end))
    stopifnot(length(first) == 1L, length(last) == 1L, first < last)
    lines[first:(last - 1L)]
  }
  source_env <- environment()
  eval(parse(text = take(file.path(archive, "scripts/Figure_4_models.R"), "  levels4 <-", "  f_m <-")),
       envir = source_env)
  eval(parse(text = take(file.path(archive, "scripts/V8_figure_s4.R"), "  pool <-", "  conformance <-")),
       envir = source_env)

  join_test <- function(fits, n, kind) {
    terms <- names(coef(fits[[1L]]))
    class_terms <- grep("^trajectory_class", terms, value = TRUE)
    stopifnot(length(class_terms) == 5L)
    q <- lapply(fits, function(f) coef(f)[class_terms])
    u <- lapply(fits, function(f) vcov(f)[class_terms, class_terms, drop = FALSE])
    stopifnot(all(vapply(u, function(x) all(is.finite(x)) && min(eigen(x, symmetric = TRUE, only.values = TRUE)$values) > 0, TRUE)))
    result <- mitml::testConstraints(qhat = q, uhat = u, constraints = class_terms,
                                    method = "D1", df.com = n - length(terms))$test[1, ]
    stopifnot(unname(result["df1"]) == 5L, is.finite(result["P(>F)"]))
    data.table(F = unname(result["F.value"]), df1 = unname(result["df1"]),
               df2 = unname(result["df2"]), p_value = unname(result["P(>F)"]),
               RIV = unname(result["RIV"]),
               method = if (kind == "Firth logistic") "Approximate D1 pooled Wald" else "D1 pooled Wald")
  }

  fit_endpoint <- function(draws, outcome, endpoint, rhs, model, kind, time = NULL) {
    n <- nrow(draws[[1]])
    events <- sum(draws[[1]][[endpoint]])
    stopifnot(all(vapply(draws, function(d) identical(d[[endpoint]], draws[[1]][[endpoint]]) &&
      identical(d$trajectory_class, draws[[1]]$trajectory_class), TRUE)))
    cat(variant, outcome, model, kind, "n =", n, "deaths =", events, "\n")
    flush.console()
    warnings <- data.table()
    ph <- data.table()
    left <- if (kind == "Cox") sprintf("Surv(%s,%s)", time, endpoint) else endpoint
    formula <- as.formula(paste(left, "~", rhs))
    fits <- lapply(seq_along(draws), function(i) {
      d <- draws[[i]]
      stopifnot(all(complete.cases(d[, all.vars(formula), drop = FALSE])))
      if (kind == "Firth logistic") return(firth_fit(formula, d, profile = variant != "old"))
      if (kind == "Logistic") {
        fit <- glm(formula, data = d, family = binomial(), na.action = na.fail)
        stopifnot(isTRUE(fit$converged))
        return(fit)
      }
      withCallingHandlers(
        coxph(formula, data = d, ties = "efron", x = TRUE, na.action = na.fail),
        warning = function(w) {
          warnings <<- rbind(warnings, data.table(imputation = i, warning = conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
    })
    if (nrow(warnings)) {
      warnings[, `:=`(outcome = outcome, model = model, kind = kind)]
    }
    if (kind == "Cox" && !nrow(warnings)) {
      ph <- rbindlist(lapply(seq_along(fits), function(i) {
        z <- cox.zph(fits[[i]], transform = "km", terms = TRUE)$table
        data.table(outcome = outcome, model = model, imputation = i, term = rownames(z),
                   chisq = z[, "chisq"], df = z[, "df"], p_value = z[, "p"])
      }))
    }
    # The old Firth intervals already exist in the V14 archive. Refit only for D1.
    suppress_estimates <- variant == "old" || (kind == "Cox" && nrow(warnings) && variant == "culture")
    effects <- if (suppress_estimates) {
      data.table()
    } else if (kind == "Cox") {
      pool(fits, model, outcome, n, events)[, .(term, estimate, ratio, lower = conf_low, upper = conf_high,
                                              p_value, ci_method = "Rubin pooled Wald")]
    } else {
      pool_one(fits, draws, n, events, "landmark", outcome, model, kind == "Firth logistic")[
        , .(term, estimate, ratio = OR, lower, upper, p_value, ci_method)]
    }
    if (nrow(effects)) {
      stopifnot(all(is.finite(effects$estimate)), all(effects$lower < effects$ratio & effects$ratio < effects$upper))
      effects[, `:=`(outcome = outcome, model = model, kind = kind, n = n, events = events)]
    }
    joint <- if (kind == "Cox" && nrow(warnings) && variant == "culture") {
      data.table(F = NA_real_, df1 = 5L, df2 = NA_real_, p_value = NA_real_,
                 RIV = NA_real_, method = "Unavailable: unstable categorical Cox fit")
    } else {
      join_test(fits, n, kind)
    }
    joint[, `:=`(outcome = outcome, model = model, kind = kind, n = n, events = events)]
    list(effects = effects, joint = joint, ph = ph, warnings = warnings)
  }

  result <- list()
  if (variant %in% c("old", "main", "strict", "culture")) {
    raw_path <- if (variant == "old") file.path(original, "MIMIC_landmark.csv") else
      file.path(dir, "private", paste0(variant, "_mimic.csv"))
    imp_path <- if (variant == "old") file.path(original, sprintf("MIMIC_imp%02d.csv", 1:10)) else
      file.path(dir, "private", sprintf("%s_mimic_imp%02d.csv", variant, 1:10))
    raw <- fread(raw_path, data.table = FALSE)
    draws <- lapply(imp_path, function(p) {
      d <- fread(p, data.table = FALSE)
      stopifnot(identical(d$stay_id, raw$stay_id), identical(d$trajectory_class, raw$trajectory_class),
                isTRUE(all.equal(d$icu_time_days, raw$icu_time_days, tolerance = 1e-12)),
                isTRUE(all.equal(d$hosp_time_days, raw$hosp_time_days, tolerance = 1e-12)),
                identical(d$icu_death, raw$icu_death), identical(d$hosp_death, raw$hosp_death))
      droplevels(prep(d))
    })
    stopifnot(nrow(raw) == 4540L, sum(raw$icu_death) == 1123L, sum(raw$hosp_death) == 1366L,
              sum(raw$hosp_time_valid == 1L) == 4539L)
    models <- c(Model2 = covars, Model3 = paste(covars, "+ charlson + fluid_l"))
    if (variant == "old") models["Model3"] <- paste(covars, "+ charlson + infection_site + fluid_l")
    if (variant == "culture") models <- c(Model3 = paste(covars, "+ charlson + infection_site + fluid_l"))
    for (model in names(models)) {
      for (outcome in c("ICU", "Hospital")) {
        is_icu <- outcome == "ICU"
        endpoint <- if (is_icu) "icu_death" else "hosp_death"
        time <- if (is_icu) "icu_time_days" else "hosp_time_days"
        cox_draws <- if (is_icu) draws else lapply(draws, function(x) x[x$hosp_time_valid == 1L, , drop = FALSE])
        result[[length(result) + 1L]] <- fit_endpoint(draws, outcome, endpoint, models[[model]], model, "Firth logistic")
        result[[length(result) + 1L]] <- fit_endpoint(cox_draws, outcome, endpoint, models[[model]], model, "Cox", time)
      }
    }
  } else {
    monitor <- fread("修改_1/R1-M2_HiRID尺度与近似地标/private/post_landmark_monitoring.csv")
    vars <- c("trajectory_class", "age10", "sex", "sofa_non_cv", "baseline_lactate", "map10", "icu_death")
    for (scenario in c("old", "main")) {
      which_file <- if (scenario == "old") file.path(original, "HiRID_trajectory.csv") else
        file.path(dir, "private/main_hirid.csv")
      raw <- fread(which_file, data.table = FALSE)
      d <- prep(clip(raw, numeric_core, paste0("HiRID_", scenario)), "sex")
      d <- d[d$patientid %in% monitor$patientid & !is.na(d$icu_death), ]
      stopifnot(nrow(d) == 1563L, sum(d$icu_death) == 281L)
      imp <- d[vars]
      imp$trajectory_class <- relevel(imp$trajectory_class, ref = "C5")
      targets <- names(imp)[colSums(is.na(imp)) > 0]
      stopifnot(all(targets %in% c("sofa_non_cv", "baseline_lactate")))
      pub(data.table(variable = names(imp), missing = colSums(is.na(imp)), n = nrow(imp)),
          paste0("HiRID_", scenario, "_missing_before_imputation"))
      mi <- impute_pmm(imp, targets, 20261016L, paste0("HiRID_", scenario))
      draws <- lapply(mi$draws, function(x) {
        x$trajectory_class <- factor(x$trajectory_class, levels = levels4)
        x
      })
      rhs <- sub("gender", "sex", covars)
      fit <- fit_endpoint(draws, "ICU", "icu_death", rhs, "Model2", "Logistic")
      duplicated_model <- fit
      for (k in c("effects", "joint")) {
        fit[[k]][, scenario := scenario]
        duplicated_model[[k]] <- copy(fit[[k]])[, model := "Model3"]
      }
      result <- c(result, list(fit, duplicated_model))
    }
  }
  for (kind in c("effects", "joint", "ph", "warnings")) {
    tab <- rbindlist(lapply(result, `[[`, kind), fill = TRUE)
    if (nrow(tab)) pub(tab, paste0(variant, "_", kind))
  }
  cat("Landmark refit finished:", variant, "\n")
}
