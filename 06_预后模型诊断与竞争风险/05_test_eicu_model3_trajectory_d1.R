local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  project <- "/path/to/VNERi/修改_1"
  analysis <- file.path(project, "R1-M2_三库统一有效在药窗_LCMM", "V8对齐图表")
  work <- file.path(analysis, "private", "Figure_3_4")
  audit <- file.path(analysis, "audit")
  scripts <- file.path(analysis, "scripts")
  output <- Sys.getenv("VNERI_EICU_JOINT_TEST_OUTPUT", unset = audit)
  stopifnot(dir.exists(output))
  suppressPackageStartupMessages(library(data.table))
  sys.source(file.path(project, "R1-M2_C4参照与构念核查", "scripts", "refit_firth_helpers.R"),
             envir = environment())

  # Reuse the Figure 4 preparation and imputation code, including their original seeds.
  # The audit files for the original fit are read-only in this run.
  pub <- function(...) invisible(NULL)
  private <- dirname(work)
  model_script <- readLines(file.path(scripts, "Figure_4_models.R"), encoding = "UTF-8")
  evaluate_original <- function(first, last) {
    lo <- grep(first, model_script)
    hi <- grep(last, model_script)
    stopifnot(length(lo) == 1L, length(hi) == 1L, lo < hi)
    eval(parse(text = model_script[seq.int(lo, hi - 1L)]), envir = parent.frame())
  }
  evaluate_original("^  suppressPackageStartupMessages", "^  fit_model <-")
  evaluate_original("^  covars <-", "^  mr <-")
  evaluate_original("^  er <- prep", "^  hr <- prep")
  stopifnot(nrow(er) == 576L, sum(eh) == 560L, length(ei) == 10L,
            identical(levels(er$trajectory_class), c("C4", "C1", "C2", "C3", "C5", "C6")))

  class_terms <- paste0("trajectory_class", c("C1", "C2", "C3", "C5", "C6"))
  endpoints <- data.table(outcome = c("icu", "hospital"),
                          endpoint_label = c("ICU mortality", "Hospital mortality"),
                          response = c("icu_death", "hospital_death"),
                          expected_n = c(576L, 560L), expected_deaths = c(166L, 205L))
  reported <- fread(file.path(audit, "Figure_4_OR_values_C4_HiRID_approximate_landmark.csv"))
  reported <- reported[database == "eICU-CRD v2.0" & model == "Model3"]
  stopifnot(nrow(reported) == 10L)
  result <- lapply(seq_len(nrow(endpoints)), function(i) {
    endpoint <- endpoints[i]
    is_hospital <- endpoint$outcome == "hospital"
    keep <- if (is_hospital) eh else rep(TRUE, nrow(er))
    parts <- lapply(ei, function(d) d[keep, , drop = FALSE])
    n <- endpoint$expected_n
    deaths <- endpoint$expected_deaths
    stopifnot(all(vapply(parts, nrow, integer(1)) == n),
              all(vapply(parts, function(d) sum(d[[endpoint$response]]), 0.0) == deaths),
              all(vapply(parts, function(d) identical(d$trajectory_class, er$trajectory_class[keep]), TRUE)))
    form <- as.formula(paste(endpoint$response, "~", f_e[["Model3"]]))
    fits <- lapply(parts, function(d) firth_fit(form, d))
    terms <- names(coef(fits[[1L]]))
    stopifnot(all(class_terms %in% terms), all(vapply(fits, function(f) identical(names(coef(f)), terms), TRUE)))

    # Reproduce the reported pooled point estimates and CLIP intervals before adding the joint test.
    original <- reported[endpoint, on = "outcome"][match(class_terms, term)]
    audited <- pool_one(fits, parts, n, deaths, "eICU-CRD v2.0", endpoint$outcome, "Model3", TRUE)
    audited <- audited[match(class_terms, term)]
    fields <- c("estimate", "OR", "lower", "upper", "p_value")
    max_difference <- max(abs(as.matrix(audited[, ..fields]) - as.matrix(original[, ..fields])))
    stopifnot(identical(audited$term, original$term),
              all(original$n == n & original$events == deaths),
              is.finite(max_difference), max_difference < 1e-7)

    # D1 uses the full covariance among the five adjusted class coefficients.
    q <- lapply(fits, function(f) coef(f)[class_terms])
    u <- lapply(fits, function(f) vcov(f)[class_terms, class_terms, drop = FALSE])
    stopifnot(all(vapply(u, function(v) min(eigen(v, symmetric = TRUE, only.values = TRUE)$values) > 0, TRUE)))
    df_complete <- n - length(terms)
    test <- mitml::testConstraints(qhat = q, uhat = u, constraints = class_terms,
                                   method = "D1", df.com = df_complete)
    entry <- test$test[1L, ]
    stopifnot(all(c("F.value", "df1", "df2", "P(>F)", "RIV") %in% names(entry)))
    f <- unname(entry["F.value"])
    df_num <- unname(entry["df1"])
    df_den <- unname(entry["df2"])
    p <- unname(entry["P(>F)"])
    riv <- unname(entry["RIV"])
    qbar <- rowMeans(do.call(cbind, q))
    ubar <- Reduce("+", u) / length(u)
    between <- cov(t(do.call(cbind, q)))
    riv_check <- (1 + 1 / length(q)) * sum(diag(solve(ubar, between))) / length(class_terms)
    f_check <- drop(crossprod(qbar, solve(ubar, qbar))) / (length(class_terms) * (1 + riv_check))
    # testConstraints uses numerical derivatives even for linear constraints.
    stopifnot(df_num == 5, is.finite(df_den), df_den > 0,
              abs(riv - riv_check) < 1e-8, abs(f - f_check) < 1e-7,
              abs(pf(f, df_num, df_den, lower.tail = FALSE) - p) < 1e-12)
    cat(endpoint$endpoint_label, ": D1 F(", df_num, ", ", df_den, ") = ", f,
        ", p = ", format(p, digits = 12), "\n", sep = "")
    data.table(cohort = "eICU-CRD", outcome = endpoint$endpoint_label, model = "Model 3",
      model_type = "Firth logistic", reference_class = "C4", n = n, deaths = deaths,
      imputed_datasets = length(fits), method = "Approximate D1 pooled multivariate Wald F test",
      f_statistic = f, numerator_df = df_num, denominator_df = df_den, p_value = p,
      relative_increase_in_variance = riv, complete_data_df = df_complete,
      max_abs_difference_vs_Figure4 = max_difference)
  })
  fwrite(rbindlist(result), file.path(output, "eICU_Model3_trajectory_class_joint_Wald_D1.csv"), bom = TRUE)
  message("eICU Model 3 joint Wald tests complete")
})
