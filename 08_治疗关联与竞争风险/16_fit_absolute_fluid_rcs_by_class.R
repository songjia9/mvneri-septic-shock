local({
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
  })
  setDTthreads(2)
  revision <- "修改_1"
  previous <- file.path(revision, "R1-M1_新版液体Logistic_RCS")
  destination <- file.path(previous, "C1-C6")
  input <- readRDS(file.path(revision, "R1-M1_新版治疗异质性数据提取/v2/private/协变量多重插补_20套.rds"))
  endpoints <- fread(file.path(revision,
                               "R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"),
                      select = c("stay_id", "trajectory_class", "landmark_time", "icu_endtime", "icu_death"))
  fluid <- input$patient[, .(stay_id, trajectory_class, age, sex = factor(sex),
                              charlson_index, rrt_24h_documented, landmark_time,
                              volume_ml = total_fluid_24h_ml)]
  shifted <- input$icu_admission_fluids[, .(stay_id, window_end, volume_ml = total_fluid_24h_ml)]
  stopifnot(!anyDuplicated(fluid$stay_id), !anyDuplicated(shifted$stay_id), !anyDuplicated(endpoints$stay_id),
            nrow(fluid) == 4540L, sum(!is.na(fluid$volume_ml)) == 4316L, nrow(shifted) == 223L,
            !anyNA(shifted$volume_ml), all(shifted$stay_id %in% fluid$stay_id),
            !any(shifted$stay_id %in% fluid[!is.na(volume_ml), stay_id]))
  endpoints <- endpoints[match(fluid$stay_id, stay_id)]
  stopifnot(identical(fluid$stay_id, endpoints$stay_id),
            identical(fluid$trajectory_class, endpoints$trajectory_class),
            all(fluid$landmark_time == endpoints$landmark_time))
  fluid[, `:=`(window_end = landmark_time, icu_end = endpoints$icu_endtime, icu_death = endpoints$icu_death)]
  fluid[shifted, on = "stay_id", `:=`(volume_ml = i.volume_ml, window_end = i.window_end)]
  fluid <- fluid[!is.na(volume_ml)]
  fluid[, volume_l := volume_ml / 1000]
  classes <- paste0("C", 1:6)
  stopifnot(nrow(fluid) == 4539, sum(fluid$icu_death) == 1123, all(fluid$icu_death %in% c(0, 1)),
            all(fluid$icu_end > fluid$window_end), all(fluid$volume_l >= 0),
            setequal(unique(fluid$trajectory_class), classes))
  knots <- unname(quantile(fluid$volume_l, c(.10, .50, .90)))
  previous_knots <- fread(file.path(previous, "results/liquid_volume_support.csv"))
  stopifnot(isTRUE(all.equal(knots, as.numeric(previous_knots[, .(P10_L, P50_L, P90_L)]))))
  spline_basis <- function(x) Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)
  terms <- c("xlin", "xnl")
  basis <- spline_basis(fluid$volume_l)
  fluid[, `:=`(xlin = basis[, 1], xnl = basis[, 2])]

  covariates <- lapply(1:20, function(j) {
    imputed <- input$values[imputation == j]
    stopifnot(nrow(imputed) == 4540L, !anyDuplicated(imputed$stay_id))
    rows <- match(fluid$stay_id, imputed$stay_id)
    stopifnot(!anyNA(rows), all(is.finite(imputed$baseline_lactate_mmol_l[rows]) &
                                 imputed$baseline_lactate_mmol_l[rows] > 0))
    fluid[, .(icu_death, age, sex, sofa = imputed$baseline_sofa[rows],
               log_lactate = log2(imputed$baseline_lactate_mmol_l[rows]), charlson_index,
               rrt_24h_documented, xlin, xnl)]
  })
  baseline <- icu_death ~ age + sex + sofa + log_lactate + charlson_index + rrt_24h_documented
  linear <- update(baseline, . ~ . + xlin)
  spline <- update(linear, . ~ . + xnl)

  summarize_curve <- function(class_id) {
    members <- which(fluid$trajectory_class == class_id)
    class_n <- length(members)
    class_deaths <- sum(fluid$icu_death[members])
    bounds <- unname(quantile(fluid$volume_l[members], c(.05, .95)))
    class_data <- lapply(covariates, function(d) d[members])
    fit <- function(formula) lapply(class_data, function(d) {
      m <- glm(formula, data = d, family = binomial(), na.action = na.fail)
      stopifnot(m$converged, !m$boundary, nobs(m) == class_n, sum(m$y) == class_deaths,
                all(is.finite(coef(m))), all(diag(vcov(m)) > 0))
      m
    })
    models <- fit(spline)
    pooled_test <- function(reduced, expected_df) {
      test <- mitml::testModels(models, fit(reduced), method = "D1", df.com = df.residual(models[[1]]))$test
      p <- unname(test[1, "P(>F)"])
      stopifnot(test[1, "df1"] == expected_df, is.finite(p), p >= 0, p <= 1)
      p
    }
    tests <- data.table(class = class_id, p_overall = pooled_test(baseline, 2L),
                        p_non_linearity = pooled_test(linear, 1L))
    fits <- lapply(models, function(m) {
      X <- model.matrix(m)
      nuisance <- setdiff(colnames(X), terms)
      X <- X[, nuisance, drop = FALSE]
      list(design = X, offset = drop(X %*% coef(m)[nuisance]),
           spline_coef = coef(m)[terms], V = vcov(m)[c(nuisance, terms), c(nuisance, terms)])
    })
    predict_risk <- function(x) {
      z <- drop(spline_basis(x))
      estimates <- vapply(fits, function(m) {
        p <- plogis(m$offset + sum(z * m$spline_coef))
        risk <- mean(p)
        dp <- p * (1 - p)
        # Differentiate the cohort-standardized probability, then
        # convert its variance to the logit scale before pooling.
        grad <- c(drop(crossprod(m$design, dp)) / class_n, z * mean(dp)) / (risk * (1 - risk))
        c(logit = qlogis(risk), variance = drop(crossprod(grad, m$V %*% grad)))
      }, numeric(2))
      pool <- mice::pool.scalar(estimates[1, ], estimates[2, ], n = class_n, k = nrow(fits[[1]]$V))
      stopifnot(is.finite(pool$t), pool$t > 0, pool$df > 0)
      interval <- plogis(pool$qbar + c(-1, 1) * qt(.975, pool$df) * sqrt(pool$t))
      data.table(volume_l = x, risk = plogis(pool$qbar), lower = interval[1], upper = interval[2])
    }
    prediction <- rbindlist(lapply(seq(bounds[1], bounds[2], length.out = 181), predict_risk))
    list(
      points = prediction[, class := class_id],
      tests = tests,
      size = data.table(class = class_id, patients = class_n, ICU_deaths = class_deaths,
                        p05_l = bounds[1], p95_l = bounds[2], fits_verified = length(fits))
    )
  }
  results <- lapply(classes, summarize_curve)
  curve <- rbindlist(lapply(results, `[[`, "points"))
  size <- rbindlist(lapply(results, `[[`, "size"))
  tests <- rbindlist(lapply(results, `[[`, "tests"))
  stopifnot(sum(size$patients) == 4539, sum(size$ICU_deaths) == 1123, all(size$fits_verified == 20),
            all(curve$lower > 0 & curve$lower <= curve$risk & curve$upper >= curve$risk & curve$upper < 1))
  fwrite(size, file.path(destination, "results/cohort_by_class.csv"))
  fwrite(curve, file.path(destination, "results/adjusted_ICU_mortality_curves.csv"))
  fwrite(tests, file.path(destination, "results/fluid_RCS_tests_by_class.csv"))
  fwrite(data.table(percentile = c(10, 50, 90), volume_l = knots),
         file.path(destination, "results/RCS_knots.csv"))

  labels <- setNames(sprintf("%s | n = %s", size$class, format(size$patients, big.mark = ",", trim = TRUE)),
                     size$class)
  curve[, panel := factor(labels[class], levels = labels)]
  format_p <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
  tests[, `:=`(panel = factor(labels[class], levels = labels),
               label = paste0("p for overall: ", format_p(p_overall),
                              "\np for non-linearity: ", format_p(p_non_linearity)))]
  palette <- c(C1 = "#123F83", C2 = "#E31C19", C3 = "#39AA39",
               C4 = "#258EAC", C5 = "#875A92", C6 = "#F2A48D")
  figure <- ggplot(curve, aes(volume_l, risk, colour = class, fill = class)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .15, colour = NA) +
    geom_line(linewidth = .9) +
    geom_text(data = tests, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -.04, vjust = 1.2, size = 3.35, lineheight = 1.05, colour = "black") +
    facet_wrap(~panel, ncol = 3, scales = "free") +
    scale_colour_manual(values = palette) +
    scale_fill_manual(values = palette) +
    scale_x_continuous(expand = expansion(mult = c(.045, .045))) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1),
                       expand = expansion(mult = c(.055, .25))) +
    labs(title = "ICU mortality: first 24-hour intravenous intake by trajectory class",
         x = "Total 24-hour intravenous intake (L)", y = "Adjusted ICU mortality (95% CI)") +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(legend.position = "none", axis.text = element_text(colour = "black"),
          strip.background = element_rect(fill = "grey95", colour = "grey60"),
          strip.text = element_text(face = "bold", colour = "black"),
          panel.spacing = grid::unit(1.18, "lines"), plot.title.position = "plot",
          plot.title = element_text(face = "plain", size = 15, margin = margin(b = 8)),
          plot.margin = margin(12, 15, 12, 12))
  stem <- file.path(destination, "figures/MIMIC_IV_fluid_ICU_mortality_C1-C6_RCS")
  ggsave(paste0(stem, ".pdf"), figure, width = 12.8, height = 8, device = pdf, bg = "white")
  ggsave(paste0(stem, ".jpg"), figure, width = 12.8, height = 8, dpi = 300, device = ragg::agg_jpeg, bg = "white")
  ggsave(paste0(stem, ".tiff"), figure, width = 12.8, height = 8, dpi = 300, device = ragg::agg_tiff,
         compression = "lzw", bg = "white")
  writeLines(c(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")),
               "Six separate multivariable logistic RCS models in each of 20 imputed datasets.",
               "Predictions are standardized within each class and drawn from the class-specific P5 to P95."),
             file.path(destination, "results/execution.txt"))
  cat("Six class-specific ICU mortality curves verified: 4,539 participants, 1,123 ICU deaths.\n")
})
