local({
  cwd <- getwd()
  on.exit(setwd(cwd))
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(survival)
    library(patchwork)
  })
  setDTthreads(2)
  root <- "修改_1/R1-M1_新版液体激素Cox"
  out <- file.path(root, "敏感性分析/02_液体体重标准化")
  inputs <- readRDS("修改_1/R1-M1_新版治疗异质性数据提取/v2/private/协变量多重插补_20套.rds")
  weight <- fread(file.path(out, "private/weight_completed_4539.csv"))
  intervals <- readRDS(file.path(root, "private/models_and_imputations.rds"))$fluid$intervals
  source("修改_1/R1-M1_液体激素模型重跑/scripts/model_helpers.R", local = TRUE)
  source("修改_1/R1-M1_液体含载体液中位数重跑/scripts/fixed_cox_imputation.R", local = TRUE)
  source(file.path(root, "smc_cox_imputation.R"), local = TRUE)
  setwd(out)
  write_result <- function(x, name) fwrite(x, file.path("results", paste0(name, ".csv")), na = "")
  checkpoint <- function(message) {
    cat(message, "\n")
    cat(format(Sys.time()), message, "\n", file = "audit/progress.log", append = TRUE)
  }

  classes <- paste0("C", 1:6)
  d <- inputs$patient[, .(stay_id, trajectory_class, age10 = age / 10, gender = factor(sex),
                            sofa = baseline_sofa, log_lac = log2(baseline_lactate_mmol_l),
                            charlson = charlson_index, rrt = rrt_24h_documented, landmark_time,
                            fluid_ml = total_fluid_24h_ml)]
  shifted <- inputs$icu_admission_fluids[, .(stay_id, volume = total_fluid_24h_ml, window_end)]
  d[shifted, on = "stay_id", fluid_ml := i.volume]
  d <- d[!is.na(fluid_ml)]
  setorder(d, stay_id)
  intervals <- intervals[match(d$stay_id, stay_id)]
  weight <- weight[match(d$stay_id, stay_id)]
  stopifnot(nrow(d) == 4539L, !anyDuplicated(d$stay_id), !anyDuplicated(weight$stay_id),
            identical(d$stay_id, weight$stay_id), identical(d$trajectory_class, weight$trajectory_class),
            identical(d$stay_id, intervals$stay_id), sum(intervals$e) == 1123L,
            sum(intervals$tstart > 0) == 223L, all(intervals$tstop > intervals$tstart),
            all(is.finite(d$fluid_ml) & d$fluid_ml >= 0),
            all(is.finite(weight$weight_used_kg) & weight$weight_used_kg > 0))
  d[, `:=`(weight_used_kg = weight$weight_used_kg, volume = fluid_ml / weight$weight_used_kg,
           g = factor(trajectory_class, levels = classes), t = intervals$tstop, e = intervals$e)]
  write_result(data.table(
    n = nrow(d), events = sum(d$e), median_ml_kg = median(d$volume),
    q1_ml_kg = unname(quantile(d$volume, .25)), q3_ml_kg = unname(quantile(d$volume, .75))
  ), "cohort_summary")
  shifted <- shifted[match(d$stay_id, stay_id)]
  window_end <- d$landmark_time
  delayed <- !is.na(shifted$window_end)
  window_end[delayed] <- shifted$window_end[delayed]
  write_result(weight[, .(n = .N, date_only = sum(is.na(weight_used_charttime))),
                      by = weight_used_source][, weights_charted_after_fluid_window :=
    vapply(weight_used_source, function(s) sum(weight$weight_used_source == s &
                                 weight$weight_used_charttime > window_end, na.rm = TRUE), integer(1))],
    "weight_timing_by_source")

  adj <- c("age10", "gender", "sofa", "log_lac", "charlson", "rrt")
  knots <- unname(quantile(d$volume, c(.10, .50, .90)))
  rcs <- function(x) Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)
  basis <- rcs(d$volume)
  d[, `:=`(xlin = basis[, 1], xnl = basis[, 2])]
  write_result(data.table(percentile = c(10, 50, 90), ml_kg = knots), "knots")
  completion <- lapply(1:20, function(i) {
    imputed <- inputs$values[imputation == i][match(d$stay_id, stay_id)]
    stopifnot(identical(imputed$stay_id, d$stay_id), !anyNA(imputed$baseline_sofa),
              all(is.finite(imputed$baseline_lactate_mmol_l) & imputed$baseline_lactate_mmol_l > 0))
    f <- copy(d)
    f[, `:=`(sofa = imputed$baseline_sofa, log_lac = log2(imputed$baseline_lactate_mmol_l))]
    f
  })
  checkpoint("Fitting the overall and six trajectory-specific Logistic RCS curves")
  base <- reformulate(adj, response = "e")
  lin <- update(base, . ~ . + xlin)
  spl <- update(lin, . ~ . + xnl)
  terms <- c("xlin", "xnl")
  fit_curve <- function(group) {
    sel <- if (group == "Overall") seq_len(nrow(d)) else which(d$g == group)
    current <- lapply(completion, function(v) v[sel])
    fit <- function(formula) lapply(current, function(x) {
      m <- glm(formula, data = x, family = binomial(), na.action = na.fail)
      stopifnot(m$converged, !m$boundary, nobs(m) == length(sel))
      m
    })
    fits <- fit(spl)
    test <- function(reduced) {
      mitml::testModels(fits, fit(reduced), method = "D1", df.com = df.residual(fits[[1]]))$test[1, "P(>F)"]
    }
    values <- lapply(fits, function(m) {
      X <- model.matrix(m)
      nuisance <- setdiff(colnames(X), terms)
      X0 <- X[, nuisance, drop = FALSE]
      list(X = X0, eta = drop(X0 %*% coef(m)[nuisance]), b = coef(m)[terms],
           V = vcov(m)[c(nuisance, terms), c(nuisance, terms)])
    })
    estimates <- function(x) {
      z <- drop(rcs(x))
      vapply(values, function(m) {
        p <- plogis(m$eta + sum(z * m$b))
        mu <- mean(p)
        w <- p * (1 - p)
        g <- c(drop(crossprod(m$X, w)) / length(w), z * mean(w)) / (mu * (1 - mu))
        c(logit = qlogis(mu), var = drop(crossprod(g, m$V %*% g)))
      }, numeric(2))
    }
    pred <- function(x) {
      a <- estimates(x)
      q <- mice::pool.scalar(a[1, ], a[2, ], n = length(sel), k = length(coef(fits[[1]])))
      limits <- plogis(q$qbar + c(-1, 1) * qt(.975, q$df) * sqrt(q$t))
      data.table(group = group, ml_kg = x, mortality = plogis(q$qbar), lower = limits[1], upper = limits[2])
    }
    minimum <- NULL
    drawn <- unname(quantile(d$volume[sel], c(.05, .95)))
    if (group == "Overall") {
      objective <- function(x) mean(estimates(x)[1, ])
      edges <- sort(c(range(d$volume), knots))
      candidates <- c(edges, vapply(seq_len(length(edges) - 1L),
        function(i) optimize(objective, edges[i:(i + 1L)], tol = 1e-7)$minimum, numeric(1)))
      dose <- candidates[which.min(vapply(candidates, objective, numeric(1)))]
      stopifnot(dose > drawn[1], dose < drawn[2])
      minimum <- pred(dose)
    }
    grid <- sort(unique(c(seq(drawn[1], drawn[2], length.out = 181), minimum$ml_kg)))
    list(curve = rbindlist(lapply(grid, pred)), minimum = minimum,
         tests = data.table(group = group, patients = length(sel), p_overall = test(base), p_non_linearity = test(lin)))
  }
  logistic <- lapply(c("Overall", classes), fit_curve)
  curves <- rbindlist(lapply(logistic, `[[`, "curve"))
  tests <- rbindlist(lapply(logistic, `[[`, "tests"))
  nadir <- logistic[[1]]$minimum
  cutoff <- round(nadir$ml_kg, 1)
  stopifnot(nrow(nadir) == 1L, all(curves$lower > 0 & curves$upper < 1),
            all(curves$lower <= curves$mortality & curves$mortality <= curves$upper))
  write_result(curves, "Logistic_RCS_curves")
  write_result(tests, "Logistic_RCS_tests")
  write_result(copy(nadir)[, cutoff_ml_kg := cutoff], "Logistic_RCS_minimum")

  d[, treatment := as.integer(volume >= cutoff)]
  counts <- d[, .(patients = .N, ICU_deaths = sum(e)), keyby = .(class = g, high_intake = treatment)]
  stopifnot(nrow(counts) == 12L, all(counts$ICU_deaths > 0), sum(counts$patients) == 4539L)
  write_result(counts, "Cox_group_counts")
  full <- reformulate(c(adj, "g * treatment"), response = "Surv(tstart, tstop, e)")
  reduced <- reformulate(c(adj, "g", "treatment"), response = "Surv(tstart, tstop, e)")
  checkpoint(sprintf("Cox groups at %.1f mL/kg; refitting 20 model-compatible imputations", cutoff))
  imputed <- impute_treatment(d, intervals, full, "treatment", 621822L, adj, checkpoint)
  datasets <- lapply(imputed$data, function(z) to_intervals(as.data.frame(intervals), z))
  models <- cfits(full, datasets)
  null <- cfits(reduced, datasets)
  interaction <- joint(models, null, sum(d$e))
  stopifnot(interaction$df1 == 5, all(vapply(models, function(m) m$n == 4539L && m$nevent == 1123L, logical(1))))
  effects <- rbindlist(lapply(classes, function(cl) {
    nd <- datasets[[1]][rep(1L, 2L), ]
    nd$g <- factor(rep(cl, 2L), levels = classes)
    nd$treatment <- 0:1
    X <- mat_fit(models[[1]], nd)
    cbind(data.table(class = cl), contrast_rows(models, rbind(X[2, ] - X[1, ]), sum(d$e)))
  }))
  write_result(effects, "Cox_effects")
  write_result(interaction, "Cox_interaction")
  ph <- rbindlist(lapply(seq_along(models), function(i) {
    o <- cox.zph(models[[i]], transform = "identity")$table
    data.table(imputation = i, term = rownames(o), p = o[, 3])
  }))
  write_result(ph[, .(imputations = .N, n_p_lt_0_05 = sum(p < .05), median_p = median(p)), by = term], "Cox_PH_summary")
  saveRDS(list(imputations = imputed, models = models, intervals = intervals),
          "private/Cox_models_and_imputations.rds", compress = "gzip")

  p_text <- function(x) ifelse(x < .001, "<0.001", sprintf("%.3f", x))
  test_label <- setNames(sprintf("%s | n = %s", tests$group, format(tests$patients, big.mark = ",", trim = TRUE)), tests$group)
  curves[, panel := factor(test_label[group], levels = test_label)]
  tests[, `:=`(panel = factor(test_label[group], levels = test_label),
               label = paste0("p for overall: ", p_text(p_overall), "\np for non-linearity: ", p_text(p_non_linearity)))]
  palette <- c(Overall = "#145A7E", C1 = "#123F83", C2 = "#E31C19", C3 = "#39AA39",
               C4 = "#258EAC", C5 = "#875A92", C6 = "#F2A48D")
  rcs_plot <- function(groups, title, cols) {
    ggplot(curves[group %chin% groups], aes(ml_kg, mortality, colour = group, fill = group)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .15, colour = NA) +
      geom_line(linewidth = .9) +
      geom_text(data = tests[group %chin% groups], aes(x = -Inf, y = Inf, label = label),
                inherit.aes = FALSE, hjust = -.04, vjust = 1.2, size = 3.35, lineheight = 1.05) +
      facet_wrap(~panel, ncol = cols, scales = "free") +
      scale_colour_manual(values = palette) + scale_fill_manual(values = palette) +
      scale_x_continuous(expand = expansion(mult = c(.045, .045))) +
      scale_y_continuous(labels = scales::label_percent(accuracy = 1), expand = expansion(mult = c(.08, .25))) +
      labs(title = title, x = "Total 24-hour intravenous intake (mL/kg)", y = "Adjusted ICU mortality (95% CI)") +
      theme_classic(base_size = 12, base_family = "sans") +
      theme(legend.position = "none", axis.text = element_text(colour = "black"), plot.title.position = "plot",
            strip.background = element_rect(fill = "grey95", colour = "grey60"),
            strip.text = element_text(face = "bold", colour = "black"),
            plot.title = element_text(size = 15, face = "plain", margin = margin(b = 8)),
            panel.spacing = grid::unit(1.18, "lines"), plot.margin = margin(12, 15, 12, 12))
  }
  shown <- range(curves[group == "Overall", ml_kg])
  rug <- d[between(volume, shown[1], shown[2]), .(ml_kg = volume)]
  overall <- rcs_plot("Overall", "ICU mortality: cumulative intravenous intake during the first 24 hours", 1) +
    geom_rug(data = rug, aes(x = ml_kg), inherit.aes = FALSE, colour = palette["Overall"], alpha = .08,
             sides = "b", length = grid::unit(.022, "npc")) +
    geom_point(data = nadir, aes(ml_kg, mortality), inherit.aes = FALSE, colour = palette["Overall"], size = 2.5) +
    geom_text(data = nadir, aes(ml_kg, mortality), inherit.aes = FALSE, colour = palette["Overall"],
              label = sprintf("%.1f mL/kg", nadir$ml_kg), size = 3.55, vjust = 1.8)
  strata <- rcs_plot(classes, "ICU mortality: first 24-hour intravenous intake by trajectory class", 3)

  effects[, `:=`(row = .N:1L, hr_text = sprintf("%.2f (%.2f–%.2f)", HR, lower, upper), p_text = p_text(p))]
  yrange <- c(.5, nrow(effects) + .5)
  text_column <- function(field, label) {
    ggplot(effects, aes(x = 0, y = row, label = .data[[field]])) +
      geom_text(hjust = 0, size = 3.65) + scale_y_continuous(limits = yrange, expand = c(0, 0)) +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + coord_cartesian(clip = "off") +
      labs(title = label) + theme_void(base_family = "sans") +
      theme(plot.title = element_text(size = 12, face = "plain", margin = margin(b = 7)),
            plot.margin = margin(7, 0, 7, 3))
  }
  plot_limits <- c(min(.25, .89 * min(effects$lower)), max(3, 1.12 * max(effects$upper)))
  forest <- ggplot(effects, aes(y = row)) +
    geom_hline(yintercept = effects$row, linewidth = .4, colour = "grey93") +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = .5, colour = "grey45") +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = .14, linewidth = .85, colour = "#26776A") +
    geom_point(aes(x = HR), size = 3, colour = "#26776A") +
    scale_x_log10(limits = plot_limits, breaks = c(.125, .25, .5, 1, 2, 3, 4), labels = scales::label_number()) +
    scale_y_continuous(limits = yrange, expand = c(0, 0)) +
    labs(title = "ICU mortality", x = "Hazard ratio", y = NULL) +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.title = element_text(size = 12, margin = margin(b = 7)), plot.margin = margin(7, 8, 7, 2))
  forest <- wrap_plots(text_column("class", "Trajectory class"), forest,
                       text_column("hr_text", "HR (95% CI)"), text_column("p_text", "p"),
                       nrow = 1, widths = c(2.15, 3.2, 1.75, .6)) +
    plot_annotation(title = sprintf("First 24-hour intravenous intake and ICU mortality (≥%.1f vs <%.1f mL/kg)", cutoff, cutoff),
                    theme = theme(plot.title = element_text(size = 16, colour = "#172B37", face = "plain"),
                                  plot.margin = margin(10, 15, 10, 15)))
  save_plot <- function(figure, stem, width, height) {
    filename <- file.path("figures", stem)
    temp <- tempfile(fileext = ".pdf")
    on.exit(unlink(temp))
    grDevices::quartz(file = temp, type = "pdf", width = width, height = height, bg = "white")
    tryCatch(print(figure), finally = grDevices::dev.off())
    stopifnot(file.exists(temp), file.size(temp) > 0, file.copy(temp, paste0(filename, ".pdf"), overwrite = TRUE))
    ggsave(paste0(filename, ".jpg"), figure, width = width, height = height, dpi = 300, device = ragg::agg_jpeg, bg = "white")
    ggsave(paste0(filename, ".tiff"), figure, width = width, height = height, dpi = 300,
           device = ragg::agg_tiff, compression = "lzw", bg = "white")
  }
  save_plot(overall, "Weight_normalized_ICU_mortality_RCS_overall", 8, 5.8)
  save_plot(strata, "Weight_normalized_ICU_mortality_RCS_C1-C6", 12.8, 8)
  save_plot(forest, "Weight_normalized_fluid_ICU_mortality_Cox", 11.8, 5.45)
  writeLines(c(paste("RStudio:", Sys.getenv("RSTUDIO", unset = "0")),
               "4,539 patients; 1,123 ICU deaths; 223 delayed entries. Twenty imputations.",
               "Cox cutoff: pooled adjusted Logistic RCS minimum rounded to one decimal in mL/kg."),
             "audit/execution.txt")
  checkpoint("Weight-normalized RCS and Cox figures verified")
})
