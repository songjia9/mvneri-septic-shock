# The same Efron SMC-FCS algorithm as the preceding treatment workflow.
# Use each patient's integrated risk over their actual (start, stop] intervals.
impute_treatment <- function(w, intervals, model, exposure_predictors, seed, adj, checkpoint) {
  set.seed(seed)
  expect_fields <- c("stay_id", "t", "e", "g", adj, exposure_predictors)
  w <- as.data.frame(w[, ..expect_fields])
  intervals <- as.data.frame(intervals)
  stopifnot(!anyDuplicated(w$stay_id), !is.unsorted(w$stay_id), sum(w$e) == sum(intervals$e),
            !anyNA(w[, setdiff(names(w), c("sofa", "log_lac"))]))
  patient_index <- match(intervals$stay_id, w$stay_id)
  risk_design <- hazard_design(intervals)
  fixed <- c("age10", "gender", "charlson", "rrt", "g", exposure_predictors)
  ordinal_formula <- reformulate(c(fixed, "log_lac"), response = "ord")
  ordinal_design <- reformulate(c(fixed, "log_lac"))
  lactate_design <- reformulate(c(fixed, "sofa"))
  missing_sofa <- which(is.na(w$sofa))
  missing_lactate <- which(is.na(w$log_lac))
  levels_sofa <- sort(unique(na.omit(w$sofa)))
  stopifnot(length(missing_sofa) > 0, length(missing_lactate) > 0)
  trace <- vector("list", 20)
  completed <- vector("list", 20)
  for (j in seq_len(20L)) {
    z <- w
    z$sofa[missing_sofa] <- sample(na.omit(w$sofa), length(missing_sofa), replace = TRUE)
    z$log_lac[missing_lactate] <- sample(na.omit(w$log_lac), length(missing_lactate), replace = TRUE)
    iterations <- vector("list", 10)
    for (k in seq_len(10L)) {
      fitted <- cf(model, to_intervals(intervals, z))
      if (j == 1L && k == 1L) {
        baseline_check <- fit_capture(basehaz(fitted, centered = FALSE))
        stopifnot(all(grepl("the model contains interactions", baseline_check$warn, fixed = TRUE)))
        bx <- baseline_check$value
        original <- c(0, bx$hazard)[findInterval(intervals$tstop, bx$time) + 1L] -
          c(0, bx$hazard)[findInterval(intervals$tstart, bx$time) + 1L]
        computed <- hazard_steps(risk_design, drop(fitted$x %*% coef(fitted)))
        stopifnot(max(abs(computed - original)) < 1e-7)
      }
      beta <- MASS::mvrnorm(1, coef(fitted), vcov(fitted))
      names(beta) <- names(coef(fitted))
      eta <- drop(fitted$x %*% beta)
      h <- hazard_steps(risk_design, eta)

      X <- model.matrix(ordinal_design, z)[, -1, drop = FALSE]
      prior_prob <- ordinal_draw_absolute(z, X, missing_sofa, levels_sofa, ordinal_formula)
      beta_sofa <- beta["sofa"] * levels_sofa
      h_sofa <- cond_risk(h, eta, patient_index, z$e, beta["sofa"], z$sofa)[missing_sofa]
      lw <- outer(z$e[missing_sofa], beta_sofa) - outer(h_sofa, exp(beta_sofa)) + log(prior_prob)
      stopifnot(all(rowSums(is.finite(lw)) > 0))
      weights <- exp(lw - apply(lw, 1, max))
      previous_sofa <- z$sofa
      z$sofa[missing_sofa] <- vapply(seq_along(missing_sofa),
                                    function(i) sample(levels_sofa, 1L, prob = weights[i, ]), numeric(1))
      eta <- eta + beta["sofa"] * (z$sofa - previous_sofa)[patient_index]

      X <- model.matrix(lactate_design, z)
      reg <- lm.fit(X, z$log_lac)
      stopifnot(reg$rank == ncol(X), reg$df.residual > 0)
      sd_lac <- sqrt(sum(reg$residuals^2) / rchisq(1, reg$df.residual))
      draw <- MASS::mvrnorm(1, reg$coefficients, chol2inv(chol(crossprod(X))) * sd_lac^2)
      mu <- drop(X[missing_lactate, , drop = FALSE] %*% draw)
      beta_lac <- beta["log_lac"]
      lac_risk <- cond_risk(h, eta, patient_index, z$e, beta_lac, z$log_lac)[missing_lactate]
      event <- z$e[missing_lactate]
      if (abs(beta_lac) < 1e-10) {
        z$log_lac[missing_lactate] <- rnorm(length(missing_lactate), mu, sd_lac)
      } else {
        upper <- ifelse(event == 1L, -log(pmax(lac_risk, .Machine$double.xmin)) - 1, 0)
        remaining <- seq_along(missing_lactate)
        for (trial in seq_len(10000L)) {
          if (!length(remaining)) break
          draw <- rnorm(length(remaining), mu[remaining], sd_lac)
          effect <- beta_lac * draw
          log_accept <- event[remaining] * effect - lac_risk[remaining] * exp(effect) - upper[remaining]
          stopifnot(all(log_accept <= 1e-8))
          accept <- log(runif(length(remaining))) <= log_accept
          z$log_lac[missing_lactate[remaining[accept]]] <- draw[accept]
          remaining <- remaining[!accept]
        }
        stopifnot(!length(remaining))
      }
      iterations[[k]] <- c(mean_sofa = mean(z$sofa[missing_sofa]),
                           mean_log_lactate = mean(z$log_lac[missing_lactate]), beta)
    }
    validate_imputed(w, z)
    completed[[j]] <- z
    trace[[j]] <- do.call(rbind, iterations)
    if (j %% 5L == 0L) checkpoint(sprintf("Imputations complete: %d / 20", j))
  }
  list(data = completed, trace = trace, seed = seed, n = nrow(w),
       missing = c(sofa = length(missing_sofa), baseline_lactate = length(missing_lactate)))
}
