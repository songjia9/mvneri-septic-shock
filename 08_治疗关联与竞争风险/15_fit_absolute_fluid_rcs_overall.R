local({
  original_directory <- getwd()
  on.exit(setwd(original_directory))
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
  })
  setDTthreads(2)

  revision <- "修改_1"
  input <- readRDS(file.path(revision, "R1-M1_新版治疗异质性数据提取/v2/private/协变量多重插补_20套.rds"))
  outcomes <- fread(file.path(revision,
                             "R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv"),
                     select = c("stay_id", "landmark_time", "icu_endtime", "icu_death"))
  setwd(file.path(revision, "R1-M1_新版液体Logistic_RCS"))

  fluid <- input$patient[, .(stay_id, age, sex, charlson_index, rrt_24h_documented,
                              landmark_time, volume_ml = total_fluid_24h_ml)]
  shifted <- input$icu_admission_fluids[, .(stay_id, window_end, shifted_ml = total_fluid_24h_ml)]
  stopifnot(!anyDuplicated(fluid$stay_id), !anyDuplicated(outcomes$stay_id), !anyDuplicated(shifted$stay_id),
            nrow(fluid) == 4540L, nrow(shifted) == 223L, !anyNA(shifted$shifted_ml),
            sum(!is.na(fluid$volume_ml)) == 4316L, all(shifted$stay_id %in% fluid$stay_id),
            !any(shifted$stay_id %in% fluid[!is.na(volume_ml), stay_id]))
  outcomes <- outcomes[match(fluid$stay_id, stay_id)]
  stopifnot(identical(outcomes$stay_id, fluid$stay_id), all(outcomes$landmark_time == fluid$landmark_time))
  fluid[, `:=`(window_end = landmark_time, icu_end = outcomes$icu_endtime, icu_death = outcomes$icu_death)]
  fluid[shifted, on = "stay_id", `:=`(window_end = i.window_end, volume_ml = i.shifted_ml)]
  cohort <- fluid[!is.na(volume_ml)]
  stopifnot(nrow(cohort) == 4539L, sum(cohort$icu_death) == 1123L, all(cohort$icu_death %in% c(0, 1)),
            sum(cohort$window_end > cohort$landmark_time) == 223L,
            all(cohort$icu_end > cohort$window_end), all(is.finite(cohort$volume_ml) & cohort$volume_ml >= 0))
  cohort[, `:=`(volume_l = volume_ml / 1000, sex = factor(sex))]

  knots <- unname(quantile(cohort$volume_l, c(.10, .50, .90)))
  spline_basis <- function(x) Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)
  basis <- spline_basis(cohort$volume_l)
  cohort[, `:=`(xlin = basis[, 1], xnl = basis[, 2])]
  stopifnot(identical(sort(unique(input$values$imputation)), 1:20))
  sets <- lapply(1:20, function(k) {
    complete <- input$values[imputation == k]
    stopifnot(nrow(complete) == 4540L, !anyDuplicated(complete$stay_id))
    complete <- complete[match(cohort$stay_id, stay_id)]
    stopifnot(identical(complete$stay_id, cohort$stay_id), !anyNA(complete$baseline_sofa),
              all(is.finite(complete$baseline_lactate_mmol_l) & complete$baseline_lactate_mmol_l > 0))
    as.data.frame(cohort[, .(icu_death, age, sex, sofa = complete$baseline_sofa,
                              log_lactate = log2(complete$baseline_lactate_mmol_l), charlson_index,
                              rrt_24h_documented, xlin, xnl)])
  })
  baseline <- icu_death ~ age + sex + sofa + log_lactate + charlson_index + rrt_24h_documented
  linear <- update(baseline, . ~ . + xlin)
  spline <- update(linear, . ~ . + xnl)
  fit <- function(formula) lapply(sets, function(d) glm(formula, data = d, family = binomial(), na.action = na.fail))
  models <- fit(spline)
  stopifnot(all(vapply(models, function(m) {
    m$converged && !m$boundary && nobs(m) == 4539L && sum(m$y) == 1123L &&
      all(is.finite(coef(m))) && all(diag(vcov(m)) > 0)
  }, logical(1))))

  pooled_test <- function(reduced) {
    test <- mitml::testModels(models, fit(reduced), method = "D1", df.com = df.residual(models[[1]]))$test
    unname(test[1, "P(>F)"])
  }
  tests <- data.table(p_overall = pooled_test(baseline), p_non_linearity = pooled_test(linear))
  stopifnot(all(is.finite(unlist(tests))))

  # Standardize to the observed cohort's joint covariate distribution in
  # each imputation. Pool the marginal predictions on the logit scale.
  terms <- c("xlin", "xnl")
  caches <- lapply(models, function(m) {
    design <- model.matrix(m)
    names_without_spline <- setdiff(colnames(design), terms)
    list(eta = drop(design[, names_without_spline, drop = FALSE] %*% coef(m)[names_without_spline]),
         design = design[, names_without_spline, drop = FALSE],
         beta_spline = coef(m)[terms], covariance = vcov(m))
  })
  cache <- function(x) {
    b <- drop(spline_basis(x))
    probs <- lapply(caches, function(d) plogis(d$eta + sum(b * d$beta_spline)))
    marginal_prob <- vapply(probs, mean, numeric(1))
    list(b = b, probs = probs, marginal_prob = marginal_prob, logits = qlogis(marginal_prob))
  }
  marginal_risk <- function(x) plogis(mean(cache(x)$logits))
  risk_ci <- function(x) {
    data <- cache(x)
    variance <- vapply(seq_along(caches), function(k) {
      m <- caches[[k]]
      p <- data$probs[[k]]
      slope <- p * (1 - p)
      gradient <- c(drop(crossprod(m$design, slope)) / length(slope), data$b * mean(slope))
      prob <- data$marginal_prob[k]
      gradient <- gradient / (prob * (1 - prob))
      stopifnot(length(gradient) == nrow(m$covariance))
      drop(t(gradient) %*% m$covariance %*% gradient)
    }, numeric(1))
    pooled <- mice::pool.scalar(data$logits, variance, n = nrow(cohort), k = length(coef(models[[1]])))
    stopifnot(pooled$t > 0, pooled$df > 0)
    ci <- pooled$qbar + c(-1, 1) * qt(.975, pooled$df) * sqrt(pooled$t)
    data.table(volume_l = x, risk = plogis(pooled$qbar), lower = plogis(ci[1]), upper = plogis(ci[2]))
  }

  # Check all intervals of the spline over observed intake. Compare all
  # stationary minima to the knots, both boundaries, and a dense grid.
  observed_range <- range(cohort$volume_l)
  edges <- sort(c(observed_range, knots))
  locations <- vapply(seq_len(length(edges) - 1L), function(k) {
    optimize(marginal_risk, edges[k:(k + 1L)], tol = 1e-8)$minimum
  }, numeric(1))
  candidates <- c(edges, locations)
  nadir_l <- candidates[which.min(vapply(candidates, marginal_risk, numeric(1)))]
  nadir <- risk_ci(nadir_l)
  grid <- seq(observed_range[1], observed_range[2], length.out = 401)
  stopifnot(all(vapply(grid, marginal_risk, numeric(1)) >= nadir$risk - 1e-9),
            nadir_l > observed_range[1], nadir_l < observed_range[2])
  shown <- range(c(quantile(cohort$volume_l, c(.05, .95)), nadir_l))
  plot_at <- sort(unique(c(seq(shown[1], shown[2], length.out = 201), nadir_l)))
  curve <- rbindlist(lapply(plot_at, risk_ci))
  stopifnot(all(curve$lower > 0 & curve$lower <= curve$risk & curve$risk <= curve$upper & curve$upper < 1),
            isTRUE(all.equal(curve[volume_l == nadir_l, risk], nadir$risk)))
  fwrite(curve, "results/adjusted_ICU_mortality_curve.csv")
  fwrite(nadir, "results/fitted_minimum.csv")
  fwrite(tests, "results/fluid_RCS_tests.csv")
  fwrite(data.table(P10_L = knots[1], P50_L = knots[2], P90_L = knots[3],
                    observed_min_L = observed_range[1], observed_max_L = observed_range[2],
                    plotted_min_L = shown[1], plotted_max_L = shown[2]),
         "results/liquid_volume_support.csv")

  color <- "#145A7E"
  format_p <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
  test_label <- paste0("p for overall: ", format_p(tests$p_overall),
                       "\np for non-linearity: ", format_p(tests$p_non_linearity))
  nadir_label <- sprintf("%.1f L", nadir$volume_l)
  rug <- cohort[volume_l >= shown[1] & volume_l <= shown[2], .(volume_l)]
  curve[, panel := "Overall | n = 4,539"]
  plot <- ggplot(curve, aes(volume_l, risk)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = color, alpha = .15) +
    geom_line(colour = color, linewidth = .95) +
    geom_rug(data = rug, aes(x = volume_l), inherit.aes = FALSE, colour = color, alpha = .08,
             sides = "b", length = grid::unit(.022, "npc")) +
    geom_point(data = nadir, colour = color, size = 2.5) +
    geom_text(data = nadir, label = nadir_label, vjust = 1.8, size = 3.6, colour = color) +
    annotate("text", x = -Inf, y = Inf, label = test_label, hjust = -.12, vjust = 1.1,
             size = 3.55, lineheight = 1.07, colour = "black") +
    facet_wrap(~panel) +
    scale_x_continuous(expand = expansion(mult = c(.05, .05))) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(.15, .23))) +
    labs(title = "ICU mortality: cumulative intravenous intake during the first 24 hours",
         x = "Total 24-hour intravenous intake (L)", y = "Adjusted ICU mortality (95% CI)") +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(axis.text = element_text(colour = "black"), plot.title.position = "plot",
          strip.background = element_rect(fill = "grey95", colour = "grey60"),
          strip.text = element_text(face = "bold", colour = "black"),
          plot.title = element_text(size = 15, face = "plain", margin = margin(b = 8)),
          plot.margin = margin(8, 12, 8, 12))
  output <- "figures/MIMIC_IV_fluid_adjusted_ICU_mortality_RCS"
  ggsave(paste0(output, ".pdf"), plot, width = 8, height = 5.8, device = pdf, bg = "white")
  ggsave(paste0(output, ".jpg"), plot, width = 8, height = 5.8, dpi = 300, device = ragg::agg_jpeg, bg = "white")
  ggsave(paste0(output, ".tiff"), plot, width = 8, height = 5.8, dpi = 300, device = ragg::agg_tiff,
         compression = "lzw", bg = "white")
  writeLines(c(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")),
               "4,539 participants; 1,123 ICU deaths after the respective 24-hour intake windows.",
               "Multivariable logistic regression; marginal predictions; Rubin pooling on the logit scale."),
             "audit/execution.txt")
  cat("Standardized ICU mortality curve and fitted minimum verified.\n")
})
