suppressPackageStartupMessages({library(data.table); library(lcmm)})
root <- "修改_1/B1-1_地标增量与简化轨迹对照_20261128"
private <- function(n) file.path(root, "private", n)
result <- function(n) file.path(root, "results", n)
arch <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/private"
setDTthreads(2)
w <- fread(file.path(arch, "MIMIC-IV_LCMM_input.csv"))
h <- fread("修改_1/R1-M2_mVNERi三库重算/private/MIMIC-IV_hourly.csv")
h <- h[id %in% w$id & is.finite(nee_eff)]
h[, t := hour %/% 2L + 1L]
p <- fread(private("mimic_map.csv"))
p[, `:=`(id = stay_id, hour = as.integer(sec %/% 3600), endv = sec, arterial = itemid != 220181L)]
p <- p[h[, .(id, hour, state, cmo)], on = .(id, hour), nomatch = 0L]
i <- fread("数据和代码/septic_shock_mimiciv/stage12_sensitivity_v1/audit/pressor_intervals_beyond24.csv",
           select = c("stay_id", "start_h", "end_h"))
i <- i[stay_id %in% w$id & start_h < 24 & end_h > 0 & end_h > start_h,
       .(id = stay_id, s = start_h * 3600, e = end_h * 3600)]
setkey(i, id, s, e)
hits <- foverlaps(p, i, by.x = c("id", "sec", "endv"), nomatch = 0L, which = TRUE)
on_index <- unique(hits[p$sec[xid] < i$e[yid], xid])
p[, accepted := .I %in% on_index & state == "Valid on drug" |
    state == "Valid confirmed off drug" & (is.na(cmo) | sec < cmo)]
q <- p[accepted == TRUE, .(map = if (any(arterial)) median(val[arterial]) else median(val)), by = .(id, hour)]
h[q, map := i.map, on = .(id, hour)]
rw <- h[, .(inverse_nee = median(1 / (nee_eff + .01)),
             map_nee = if (any(is.finite(map))) median((map / (nee_eff + .01))[is.finite(map)]) else NA_real_,
             map_hour_n = sum(is.finite(map)), primary_hour_n = .N), by = .(id, t)]
stopifnot(nrow(rw) == nrow(w), uniqueN(rw$id) == 4863L,
          all(is.finite(rw$inverse_nee)))
rw[w, primary := i.value, on = .(id, t)]
stopifnot(all(is.finite(rw$primary)))
fwrite(rw, private("matched_trajectory_input.csv"))
fwrite(rw[, .(development_n = uniqueN(id), primary_windows = .N, primary_hours = sum(primary_hour_n),
               map_n = uniqueN(id[is.finite(map_nee)]), map_windows = sum(is.finite(map_nee)),
               map_hours = sum(map_hour_n), exactly_same_hour_count_windows = sum(map_hour_n == primary_hour_n))],
       result("LCMM_input_support.csv"))
main <- readRDS(file.path(arch, "MIMIC-IV_selected_model.rds"))$fit
fit_one <- function(field) {
  d <- as.data.frame(rw[is.finite(get(field)), .(id, z = (t - 6.5) / 5.5, y = log10(get(field) + .1))])
  model <- hlme(y ~ z + I(z^2), random = ~1, subject = "id", data = d, ng = 1, maxiter = 300)
  stopifnot(model$conv == 1L)
  set.seed(10583L + match(field, c("inverse_nee", "map_nee")))
  attempts <- list()
  for (k in 1:3) {
    candidate <- try(lcmm::gridsearch(
      m = hlme(y ~ z + I(z^2), mixture = ~z + I(z^2), random = ~1, subject = "id", data = d,
              ng = 6, maxiter = 350),
      rep = 8L, maxiter = 15L, minit = model), silent = TRUE)
    attempts[[k]] <- candidate
    if (inherits(candidate, "hlme")) {
      cat(field, "batch", k, "convergence", candidate$conv, "ll", candidate$loglik,
          "class sizes", tabulate(candidate$pprob$class, 6L), "\n")
    } else cat(field, k, as.character(candidate), "\n")
    flush.console()
  }
  valid <- Filter(function(f) inherits(f, "hlme") && f$conv == 1L &&
    all(tabulate(f$pprob$class, 6L) > 0L), attempts)
  stopifnot(length(valid) >= 1L)
  best <- valid[[which.max(vapply(valid, function(f) f$loglik, 0.0))]]
  saveRDS(best, private(paste0(field, "_fit.rds")))
  diag <- data.table(benchmark = field, n = best$ns, windows = nrow(d), conv = best$conv,
                    logLik = best$loglik, BIC = best$BIC, min_n = min(tabulate(best$pprob$class, 6L)),
                    starts = 24L, batches_converged = length(valid))
  fwrite(diag, result(paste0(field, "_fit_audit.csv")))
  as.data.table(best$pprob)[, .(id, label = class)]
}
task <- commandArgs(trailingOnly = TRUE)
if (length(task) == 0L) task <- c("inverse_nee", "map_nee")
stopifnot(all(task %in% c("inverse_nee", "map_nee")))
for (f in task) fwrite(fit_one(f), private(paste0(f, "_labels.csv")))
