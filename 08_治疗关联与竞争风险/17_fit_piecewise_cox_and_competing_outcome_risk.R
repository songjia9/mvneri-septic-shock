local({
  root <- "/path/to/VNERi"
  temp_dir <- "/tmp/vneri-fluid-audit.5lY831"
  suppressPackageStartupMessages(library(survival))
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(2L)
  source(file.path(root, "修改_1/R1-M1_液体激素模型重跑/scripts/model_helpers.R"), local = TRUE)
  archive <- file.path(root, "修改_1/R1-M1_新版液体激素Cox")
  fluid <- readRDS(file.path(archive, "private/models_and_imputations.rds"))$fluid
  intervals <- as.data.frame(fluid$intervals)
  inputs <- lapply(fluid$imputation$data, function(x) as.data.frame(to_intervals(intervals, x)))
  base <- inputs[[1L]]
  patterns <- as.data.frame(fread(file.path(archive, "results/fluid_counts.csv")))
  old <- as.data.frame(fread(file.path(archive, "results/fluid_effects.csv")))
  classes <- levels(base$g)
  periods <- 1:3
  horizons <- c(7, 14)
  counts <- aggregate(cbind(patients = rep(1L, nrow(base)), ICU_deaths = base$e,
                            delayed_entries = as.integer(base$tstart > 0)),
                      by = list(class = as.character(base$g), high_intake = base$treatment), FUN = sum)
  counts <- counts[order(counts$class, counts$high_intake), ]
  rownames(counts) <- NULL
  stopifnot(isTRUE(all.equal(counts, patterns)), length(inputs) == 20L, nrow(base) == 4539L,
            sum(base$e) == 1123L, sum(base$tstart > 0) == 223L, max(base$tstart) < min(horizons),
            !anyDuplicated(base$stay_id), all(base$tstart >= 0 & base$tstop > base$tstart),
            all(base$e %in% 0:1), all(vapply(inputs, function(d) {
              !anyNA(d) && identical(base[, setdiff(names(base), c("sofa", "log_lac"))],
                                    d[, setdiff(names(base), c("sofa", "log_lac"))])
            }, logical(1L))))
  counts$discharges <- counts$patients - counts$ICU_deaths
  adjustments <- c("age10", "gender", "sofa", "log_lac", "charlson", "rrt")
  period_ends <- c(3, 7, Inf)
  period_starts <- c(0, 3, 7)
  as_periods <- function(d) {
    blocks <- lapply(periods, function(k) {
      p <- d[d$tstart < period_ends[k] & d$tstop > period_starts[k], ]
      p$left <- pmax(p$tstart, period_starts[k])
      p$right <- pmin(p$tstop, period_ends[k])
      p$death <- as.integer(p$e == 1L & p$tstop <= period_ends[k])
      p$discharge <- as.integer(p$e == 0L & p$tstop <= period_ends[k])
      p$period <- k
      p
    })
    r <- do.call(rbind, blocks)
    r$risk_stratum <- interaction(r$g, r$period, drop = TRUE)
    stopifnot(all(r$left < r$right), sum(r$death) == sum(d$e),
              sum(r$discharge) == sum(d$e == 0L),
              abs(sum(r$right - r$left) - sum(d$tstop - d$tstart)) < 1e-7)
    r
  }
  base_period <- as_periods(base)
  support <- aggregate(cbind(at_risk = rep(1L, nrow(base_period)), death = base_period$death,
                             discharge = base_period$discharge,
                             days = base_period$right - base_period$left),
                       by = base_period[c("g", "treatment", "period")], FUN = sum)
  term <- function(g, p) paste0("fluid_", g, "_p", p)
  a_terms <- unlist(lapply(periods, function(p) term(classes, p)))
  first_warnings <- character()
  run_cox <- function(d, y) {
    s <- as_periods(d)
    X <- model.matrix(reformulate(adjustments), s)[, -1, drop = FALSE]
    covariates <- lapply(periods, function(p) {
      a <- as.data.frame(X * (s$period == p))
      names(a) <- paste0("adj_", names(a), "_p", p)
      a
    })
    for (p in periods) for (g in classes) {
      s[[term(g, p)]] <- s$treatment * (s$period == p & s$g == g)
    }
    s <- do.call(cbind, c(list(s), covariates))
    adjust_terms <- unlist(lapply(covariates, names))
    f <- reformulate(c(a_terms, adjust_terms, "strata(risk_stratum)"),
                     response = paste0("Surv(left, right, ", y, ")"))
    ans <- fit_capture(coxph(f, data = s, cluster = stay_id, ties = "efron",
                            control = coxph.control(iter.max = 80L)))
    if (length(ans$warn)) first_warnings <<- c(first_warnings, paste(y, ans$warn))
    fit <- ans$value
    stopifnot(!any(grepl("converg|singular|infinite|ran out", ans$warn, ignore.case = TRUE)),
              sum(s[[y]]) == fit$nevent, all(is.finite(coef(fit))), all(diag(vcov(fit)) > 0),
              !is.null(fit$naive.var))
    fit
  }
  pool_cox <- function(fits, y) {
    cn <- names(coef(fits[[1L]]))
    events <- fits[[1L]]$nevent
    estimates <- contrast_rows(fits, diag(length(cn))[match(a_terms, cn), , drop = FALSE], events)
    rows <- expand.grid(g = classes, period = periods, stringsAsFactors = FALSE)
    HRs <- cbind(rows, as.data.frame(estimates), event = y)
    coefficient_row <- function(g, p) as.numeric(cn == term(g, p))
    differences <- function(g) do.call(rbind, lapply(2:3, function(p) {
      coefficient_row(g, p) - coefficient_row(g, 1L)
    }))
    tests <- do.call(rbind, lapply(c(classes, "Overall"), function(g) {
      L <- if (g == "Overall") do.call(rbind, lapply(classes, differences)) else differences(g)
      cbind(g = g, as.data.frame(contrast_set(fits, L, events)), event = y)
    }))
    list(HRs = HRs, tests = tests)
  }
  status_at <- function(d, day) {
    factor(ifelse(d$tstop > day, "ICU", ifelse(d$e == 1L, "death", "discharge")),
           levels = c("ICU", "death", "discharge"))
  }
  predict_multinom <- function(X, b) {
    lp <- cbind(0, X %*% t(b))
    prob <- exp(lp - apply(lp, 1L, max))
    prob / rowSums(prob)
  }
  multinom_estimates <- function(d, day, verify) {
    d$state <- status_at(d, day)
    d$log_entry <- log1p(24 * d$tstart)
    form <- reformulate(c("g * treatment", adjustments, "log_entry"), response = "state")
    fitted <- nnet::multinom(form, data = d, Hess = TRUE, trace = FALSE, maxit = 1000L, reltol = 1e-12)
    b <- coef(fitted)
    V <- vcov(fitted)
    r <- ncol(b)
    stopifnot(fitted$convergence == 0L, all(is.finite(b)), all(is.finite(V)), all(diag(V) > 0),
              rcond(fitted$Hessian) > 1e-10,
              identical(colnames(V), c(paste0("death:", colnames(b)), paste0("discharge:", colnames(b)))))
    rows <- lapply(classes, function(g) {
      z <- d[d$g == g, ]
      X <- lapply(0:1, function(a) {
        z$treatment <- a
        model.matrix(delete.response(terms(fitted)), z)[, colnames(b), drop = FALSE]
      })
      preds <- lapply(X, predict_multinom, b = b)
      risks <- vapply(preds, colMeans, numeric(3L))
      stopifnot(max(abs(colSums(risks) - 1)) < 1e-10)
      do.call(rbind, lapply(2:3, function(j) {
        grad <- lapply(1:2, function(i) {
          P <- preds[[i]]
          unlist(lapply(2:3, function(k) colMeans(X[[i]] * (P[, j] * ((j == k) - P[, k])))))
        })
        q <- c(risks[j, ], diff(risks[j, ]))
        if (verify && g %in% c("C3", "C5")) {
          f <- function(v) {
            beta <- matrix(v, 2L, r, byrow = TRUE)
            vapply(X, function(a) mean(predict_multinom(a, beta)[, j]), numeric(1L))
          }
          deriv_check <- numDeriv::jacobian(f, c(t(b)))
          stopifnot(max(abs(deriv_check - do.call(rbind, grad))) < 1e-6)
        }
        L <- rbind(grad[[1L]] / (q[1L] * (1 - q[1L])), grad[[2L]] / (q[2L] * (1 - q[2L])),
                   grad[[2L]] - grad[[1L]])
        data.frame(g = g, day = day, event = rownames(b)[j - 1L], estimand = c("low", "high", "RD"),
                   Q = c(qlogis(q[1:2]), q[3L]), U = rowSums((L %*% V) * L))
      }))
    })
    do.call(rbind, rows)
  }
  pool_cifs <- function(estimates) {
    d <- estimates[[1L]]
    d <- d[, setdiff(names(d), c("Q", "U"))]
    t <- t(vapply(seq_len(nrow(d)), function(i) {
      Q <- vapply(estimates, function(m) m$Q[i], numeric(1L))
      U <- vapply(estimates, function(m) m$U[i], numeric(1L))
      stopifnot(all(is.finite(Q)), all(is.finite(U) & U > 0))
      o <- mice::pool.scalar(Q, U)
      ci <- o$qbar + c(-1, 1) * qt(0.975, o$df) * sqrt(o$t)
      ans <- c(o$qbar, ci)
      if (d$estimand[i] != "RD") ans <- plogis(ans)
      c(estimate = ans[1L], lower = ans[2L], upper = ans[3L],
        p = 2 * pt(-abs(o$qbar / sqrt(o$t)), o$df))
    }, numeric(4L)))
    cbind(d, as.data.frame(t))
  }
  aj <- function(d) {
    d$state <- factor(ifelse(d$e == 1L, "death", "discharge"),
                      levels = c("censor", "death", "discharge"))
    do.call(rbind, lapply(classes, function(g) {
      z <- d[d$g == g, ]
      f <- survfit(Surv(tstart, tstop, state) ~ treatment, data = z, id = stay_id)
      s <- summary(f, times = c(3, horizons), extend = TRUE)
      stopifnot(identical(colnames(s$pstate), c("(s0)", "death", "discharge")))
      do.call(rbind, lapply(c("death", "discharge"), function(event) {
        event_idx <- match(event, colnames(s$pstate))
        # Per-arm groups have nonoverlapping patients.
        low <- s$pstate[1:3, event_idx]
        high <- s$pstate[4:6, event_idx]
        rd <- high - low
        se <- sqrt(s$std.err[1:3, event_idx]^2 + s$std.err[4:6, event_idx]^2)
        data.frame(g = g, event = event, day = c(3, horizons), low = low, high = high,
                   rd = rd, lower = rd - qnorm(0.975) * se, upper = rd + qnorm(0.975) * se)
      }))
    }))
  }
  cat("Admitted:", nrow(base), "\n")
  cox <- lapply(c("death", "discharge"), function(y) {
    cat("Cox: ", y, "\n", sep = "")
    fits <- lapply(inputs, run_cox, y = y)
    pool_cox(fits, y)
  })
  cifs <- lapply(seq_along(inputs), function(i) {
    if (i %% 5L == 0L) cat("CIF: ", i, " / 20\n", sep = "")
    do.call(rbind, lapply(horizons, function(day) multinom_estimates(inputs[[i]], day, verify = i == 1L)))
  })
  object <- list(counts = counts, old = old, support = support,
                 hr = do.call(rbind, lapply(cox, "[[", "HRs")),
                 tests = do.call(rbind, lapply(cox, "[[", "tests")),
                 adj = pool_cifs(cifs), aj = aj(base),
                 warnings = unique(first_warnings), missing = fluid$imputation$missing)
  saveRDS(object, file.path(temp_dir, "results.rds"))
  cat("Complete. Model warning count: ", length(object$warnings), "\n", sep = "")
})
