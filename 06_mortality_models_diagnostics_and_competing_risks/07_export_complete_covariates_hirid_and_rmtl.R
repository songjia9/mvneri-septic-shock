local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages({library(data.table); library(survival); library(mice)})
  dir <- "修改_1/V15_地标联动核查_20261128"
  rev <- "修改_1/V14_地标前协变量修正_20261128"
  old <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表"
  pub <- function(x, label) fwrite(x, file.path(dir, "results", paste0(label, ".csv")), na = "")
  code <- readLines(file.path(old, "scripts/Figure_4_models.R"), warn = FALSE)
  take <- function(first, last) {
    a <- which(startsWith(code, first))
    b <- which(startsWith(code, last))
    stopifnot(length(a) == 1L, length(b) == 1L, a < b)
    parse(text = code[a:(b - 1L)])
  }
  eval(take("  levels4 <-", "  f_m <-"), envir = environment())
  sys.source("修改_1/R1-M2_C4参照与构念核查/scripts/refit_firth_helpers.R", envir = environment())
  read_df <- function(p) fread(p, data.table = FALSE)
  raw <- prep(read_df(file.path(rev, "private/main_mimic.csv")))
  mi <- lapply(file.path(rev, "private", sprintf("main_mimic_imp%02d.csv", 1:10)),
               function(p) prep(read_df(p)))
  stopifnot(all(vapply(mi, function(d) identical(d$stay_id, raw$stay_id) &&
                      identical(d$trajectory_class, raw$trajectory_class), TRUE)))
  forms <- c(Model1 = "trajectory_class", Model2 = covars, Model3 = paste(covars, "+ charlson + fluid_l"))
  pooled <- function(fits, n, events, covariance = vcov, exponentiate = TRUE) {
    ks <- names(coef(fits[[1L]]))
    stopifnot(all(vapply(fits, function(f) identical(names(coef(f)), ks), TRUE)))
    rbindlist(lapply(ks, function(term) {
      q <- vapply(fits, function(f) unname(coef(f)[term]), 0.0)
      u <- vapply(fits, function(f) unname(covariance(f)[term, term]), 0.0)
      stopifnot(all(is.finite(q)), all(is.finite(u)), all(u > 0))
      if (length(fits) > 1L) {
        z <- mice::pool.scalar(q, u, n = n, k = length(ks))
        beta <- z$qbar
        se <- sqrt(z$t)
        df <- z$df
        fmi <- z$fmi
      } else {
        beta <- q[1L]
        se <- sqrt(u[1L])
        df <- Inf
        fmi <- NA_real_
      }
      ci <- beta + c(-1, 1) * qt(.975, df) * se
      e <- if (exponentiate) exp(c(beta, ci)) else c(beta, ci)
      data.table(term = term, n = n, events = events, estimate = beta, se = se, df = df, fmi = fmi,
                 ratio = e[1L], lower = e[2L], upper = e[3L], p_value = 2 * pt(-abs(beta/se), df))
    }))
  }
  all_terms <- list()
  for (mdl in names(forms)) for (ep in c("ICU", "Hospital")) {
    event <- if (ep == "ICU") "icu_death" else "hosp_death"
    time <- if (ep == "ICU") "icu_time_days" else "hosp_time_days"
    sets <- if (mdl == "Model1") list(raw) else mi
    for (kind in c("Logistic", "Cox")) {
      a <- if (kind == "Cox" && ep == "Hospital") lapply(sets, function(x) x[x$hosp_time_valid == 1L, ]) else sets
      lhs <- if (kind == "Cox") sprintf("Surv(%s,%s)", time, event) else event
      fm <- as.formula(paste(lhs, "~", forms[[mdl]]))
      fits <- lapply(a, function(x) {
        if (kind == "Cox") return(coxph(fm, data = x, ties = "efron", na.action = na.fail))
        if (mdl == "Model1") return(glm(fm, data = x, family = binomial(), na.action = na.fail))
        firth_fit(fm, x, profile = FALSE)
      })
      z <- pooled(fits, nrow(a[[1L]]), sum(a[[1L]][[event]]))
      z[, c("model", "outcome", "kind") := list(mdl, ep, kind)]
      all_terms[[length(all_terms)+1L]] <- z[!grepl("^trajectory_class", term)]
    }
  }
  pub(rbindlist(all_terms), "MIMIC_S6_full_covariates")

  vif <- rbindlist(lapply(c("Full 24-h landmark", "Hospital survival-valid landmark"), function(pop) {
    rbindlist(lapply(names(forms), function(mdl) {
      rbindlist(lapply(seq_along(mi), function(i) {
        x <- mi[[i]]
        if (startsWith(pop, "Hospital")) x <- x[x$hosp_time_valid == 1L, ]
        fm <- as.formula(paste("~", forms[[mdl]]))
        design <- model.matrix(fm, data = x)[, -1L, drop = FALSE]
        vars <- attr(terms(fm), "term.labels")
        map <- attr(model.matrix(fm, data = x), "assign")[-1L]
        v <- diag(solve(cor(design)))
        stopifnot(all(v >= 1 - 1e-8), length(v) == length(map))
        data.table(population = pop, model = mdl, term = vars[map], coefficient = names(v),
                   n = nrow(x), imputation = i, vif = unname(v))
      }))
    }))
  }))
  pub(vif, "MIMIC_S7_vif_per_imputation")
  pub(vif[, .(imputations = .N, min = min(vif), median = median(vif), max = max(vif)),
          by = .(population, model, term, coefficient, n)], "MIMIC_S7_vif")

  h0 <- read_df(file.path(rev, "private/main_hirid.csv"))
  h <- prep(clip(h0, numeric_core, "V15_HiRID"), "sex")
  monitor <- fread("修改_1/R1-M2_HiRID尺度与近似地标/private/post_landmark_monitoring.csv")
  observed <- monitor$first_seconds_after_landmark[match(h$patientid, monitor$patientid)]
  known <- !is.na(h$icu_death)
  groups <- list(full = h[known, ], anytime = h[known & !is.na(observed), ],
                 within_1h = h[known & !is.na(observed) & observed < 3600, ])
  stopifnot(identical(vapply(groups, nrow, integer(1)), c(full = 1842L, anytime = 1563L, within_1h = 1543L)))
  f2 <- as.formula(paste("icu_death ~", sub("gender", "sex", covars)))
  variables <- all.vars(f2)
  s15 <- list()
  s16 <- list()
  for (group in names(groups)) {
    g <- groups[[group]]
    inputs <- g[variables]
    inputs$trajectory_class <- relevel(inputs$trajectory_class, "C5")
    miss <- colSums(is.na(inputs))
    stopifnot(identical(names(miss)[miss > 0], "sofa_non_cv"))
    a <- impute_pmm(inputs, "sofa_non_cv", 20261016L, paste0("V15_HiRID_", group))$draws
    a <- lapply(a, function(x) {
      x$trajectory_class <- factor(x$trajectory_class, levels = levels4)
      x
    })
    f1 <- glm(icu_death ~ trajectory_class, data = g, family = binomial(), na.action = na.fail)
    f2i <- lapply(a, function(x) glm(f2, data = x, family = binomial(), na.action = na.fail))
    s15[[group]] <- rbind(pooled(list(f1), nrow(g), sum(g$icu_death))[, model := "Model1"],
                          pooled(f2i, nrow(g), sum(g$icu_death))[, model := "Model2"])[, cohort := group]
    cc <- g[complete.cases(g[variables]), ]
    ccfit <- glm(f2, data = cc, family = binomial(), na.action = na.fail)
    s16[[group]] <- pooled(list(ccfit), nrow(cc), sum(cc$icu_death))[, cohort := group]
  }
  pub(rbindlist(s15), "HiRID_S15_all_terms")
  pub(rbindlist(s16), "HiRID_S16_complete_case")

  # Complete follow-up to death or live ICU discharge for all patients.
  stopifnot(all(raw$icu_time_days > 0), all(raw$icu_death %in% 0:1), sum(raw$icu_death) == 1123L)
  tau <- 14
  loss <- pmax(tau - raw$icu_time_days, 0) * raw$icu_death
  state <- factor(ifelse(raw$icu_death == 1L, "ICU death", "Live ICU discharge"),
                  levels = c("Censor", "ICU death", "Live ICU discharge"))
  calc <- rbindlist(lapply(levels4, function(k) {
    i <- raw$trajectory_class == k
    km <- survfit(Surv(raw$icu_time_days[i], state[i]) ~ 1)
    time <- km$time[km$time < tau]
    area <- sum(diff(c(0, time, tau)) * c(0, km$pstate[km$time < tau, "ICU death"]))
    stopifnot(abs(area - mean(loss[i])) < 1e-10)
    data.table(class = k, n = sum(i), RMTL_days = area)
  }))
  pub(calc, "MIMIC_RMTL_14d_Aalen_Johansen")
  f <- as.formula(paste("loss ~", forms[["Model3"]]))
  fits <- lapply(mi, function(x) lm(f, data = transform(x, loss = loss), na.action = na.fail))
  output <- pooled(fits, nrow(raw), sum(raw$icu_death), covariance = function(fit) sandwich::vcovHC(fit, type = "HC3"),
                   exponentiate = FALSE)[grepl("^trajectory_class", term)]
  output[, tau_days := tau]
  pub(output, "MIMIC_RMTL_14d_adjusted_Model3")
  writeLines(c("RStudio core models complete", capture.output(sessionInfo())), file.path(dir, "results/core_receipt.txt"))
})
