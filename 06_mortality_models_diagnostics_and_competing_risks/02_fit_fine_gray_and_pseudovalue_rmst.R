# Refresh the adjusted models in V14 Table S25 on the revised MIMIC-IV inputs.
local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages({library(data.table); library(survival)})
  d <- "修改_1/V14_地标前协变量修正_20261128"
  archive <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
  code <- readLines(file.path(archive, "scripts/V8_figure_s4.R"), warn = FALSE)
  a <- which(startsWith(code, "  pool <-"))
  b <- which(startsWith(code, "  conformance <-"))
  stopifnot(length(a) == 1, length(b) == 1, a < b)
  eval(parse(text = code[a:(b - 1L)]), envir = environment())
  prep <- function(f) {
    x <- fread(f, data.table = FALSE)
    x$trajectory_class <- factor(x$trajectory_class, levels = c("C4", "C1", "C2", "C3", "C5", "C6"))
    x$gender <- factor(x$gender, levels = c("F", "M"))
    x$age10 <- x$age / 10
    x$map10 <- x$map_mmhg / 10
    x$fluid_l <- x$fluid_balance_ml / 1000
    x$icu_status <- factor(ifelse(x$icu_death == 1L, "ICU death", "Live ICU discharge"),
                           levels = c("Censor", "ICU death", "Live ICU discharge"))
    x
  }
  raw <- prep(file.path(d, "private/main_mimic.csv"))
  completed <- lapply(file.path(d, "private", sprintf("main_mimic_imp%02d.csv", 1:10)), prep)
  stopifnot(nrow(raw) == 4540L, sum(raw$icu_death) == 1123L, sum(raw$hosp_death) == 1366L,
            sum(raw$hosp_time_valid == 1L) == 4539L)
  model2 <- c("trajectory_class", "age10", "gender", "sofa_non_cv", "baseline_lactate", "map10")
  models <- list(Model2 = model2, Model3 = c(model2, "charlson", "fluid_l"))
  finegray_rows <- rbindlist(lapply(names(models), function(model) {
    terms <- models[[model]]
    fits <- lapply(completed, function(x) {
      input <- finegray(reformulate(c(terms, "stay_id"), response = "Surv(icu_time_days, icu_status)"),
                        data = x, etype = "ICU death", na.action = na.fail)
      stopifnot(sum(input$fgstatus) == 1123L, all(input$fgwt > 0), !anyNA(input$stay_id))
      fit <- coxph(reformulate(terms, response = "Surv(fgstart, fgstop, fgstatus)"),
                   data = input, weights = fgwt, cluster = stay_id, robust = TRUE,
                   ties = "breslow", na.action = na.fail)
      stopifnot(fit$nevent == 1123L, !is.null(fit$naive.var))
      fit
    })
    pool(fits, model, "ICU", 4540L, 1123L)[grepl("^trajectory_class", term)]
  }))
  rmst <- rbindlist(lapply(c("ICU", "Hospital"), function(outcome) {
    icu <- outcome == "ICU"
    at <- if (icu) 14 else 30
    time <- if (icu) "icu_time_days" else "hosp_time_days"
    event <- if (icu) "icu_death" else "hosp_death"
    subset <- if (icu) rep(TRUE, nrow(raw)) else raw$hosp_time_valid == 1L
    cohort <- raw[subset, , drop = FALSE]
    km <- survfit(reformulate("trajectory_class", response = sprintf("Surv(%s,%s)", time, event)),
                  data = cohort, model = TRUE)
    pv <- as.numeric(pseudo(km, times = at, type = "RMST"))
    stopifnot(length(pv) == nrow(cohort), all(is.finite(pv)))
    fits <- lapply(completed, function(x) {
      x <- x[subset, , drop = FALSE]
      x$rmst_pseudo <- pv
      lm(reformulate(models$Model3, response = "rmst_pseudo"), data = x, na.action = na.fail)
    })
    result <- pool(fits, "Model3", outcome, nrow(cohort), sum(cohort[[event]]),
                   covariance = function(fit) sandwich::vcovHC(fit, type = "HC3"), exp_scale = FALSE)
    result <- result[grepl("^trajectory_class", term)]
    result$tau_days <- at
    result
  }))
  stopifnot(nrow(finegray_rows) == 10L, nrow(rmst) == 10L)
  fwrite(finegray_rows, file.path(d, "results/adjusted_fine_gray.csv"))
  fwrite(rmst, file.path(d, "results/adjusted_rmst.csv"))
  cat("Revised MIMIC-IV Fine–Gray and RMST exports complete\n")
})
