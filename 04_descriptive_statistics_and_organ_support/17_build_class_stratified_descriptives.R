local({
  model <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  work <- file.path(model, "V8对齐图表/更新附表S1-S3")
  sys.source(file.path(model, "V8对齐图表/scripts/setup.R"), envir = environment())
  setDTthreads(2)
  prepared <- "数据和代码/table_expansion_20261031"
  archived <- as.data.table(readRDS(file.path(prepared, "private/table_analysis_data.rds")))
  spec <- fread(file.path(manuscript, "table_expansion_20261031/audit/table_variable_specification.csv"))
  rows <- fread(file.path(work, "audit/V8_table_rows.csv"))
  pressure <- c("dap_arterial_only", "dap_cuff_only", "dap_both")
  extra <- c(pressure, "af_24h", "dobutamine_24h", "milrinone_24h")
  short <- setNames(c("mimic", "eicu", "hirid"), db_keys)
  hourly <- setNames(file.path("修改_1/R1-M2_mVNERi三库重算/private", paste0(db_keys, "_hourly.csv")), db_keys)
  hourly[["eICU"]] <- "修改_1/R1-M2_eICU_120分钟前值延续/private/eICU_hourly.csv"
  releases <- file.path(work, "private/ascertained_af_inotropes.csv")
  additional <- c("af_24h", "dobutamine_24h", "milrinone_24h")
  clinical <- fread(releases)
  dap <- fread(file.path(work, "private/dap_source_by_stay.csv"))
  expected_ids <- rbindlist(lapply(db_keys, function(db) post[[db]][, .(database = short[[db]], id)]))
  stopifnot(all(c("database", "id", additional) %in% names(clinical)),
            !anyDuplicated(clinical, by = c("database", "id")), nrow(clinical) == nrow(expected_ids),
            fsetequal(clinical[, .(database, id)], expected_ids),
            all(vapply(clinical[, ..additional], function(x) all(is.na(x) | x %in% 0:1), logical(1))),
            !anyDuplicated(dap, by = c("database", "id")), fsetequal(dap[, .(database, id)], expected_ids),
            all(rowSums(dap[, ..pressure]) == 1))
  finite <- function(x, fn) if (any(is.finite(x))) fn(x[is.finite(x)]) else NA_real_
  full <- rbindlist(lapply(db_keys, function(db) {
    code <- short[[db]]
    p <- post[[db]]
    d <- copy(archived[database == code][match(p$id, id)])
    stopifnot(nrow(d) == expected[[db]], identical(as.numeric(d$id), as.numeric(p$id)))
    d[, trajectory := p$class]
    windows <- fread(file.path(model, "private", paste0(db, "_LCMM_input.csv")))
    stopifnot(setequal(windows$id, p$id), !anyDuplicated(windows, by = c("id", "t")), all(is.finite(windows$value)))
    windows <- windows[, .(mvneri_first = if (any(t == 1)) value[t == 1] else NA_real_,
                            mvneri_median = median(value), valid_windows = .N), by = id]
    hour <- fread(hourly[[db]], select = c("id", "hour", "nee_on", "nee_eff", "mVNERi"))[id %in% p$id]
    stopifnot(nrow(hour) == 24L * nrow(d), !anyDuplicated(hour, by = c("id", "hour")), all(hour$hour %in% 0:23))
    dose <- hour[, .(mvneri_min = finite(mVNERi, min), nee_median = finite(fcoalesce(nee_on, nee_eff), median)), by = id]
    d[windows, on = "id", `:=`(mvneri_first = i.mvneri_first, mvneri_median = i.mvneri_median, valid_windows = i.valid_windows)]
    d[dose, on = "id", `:=`(mvneri_min = i.mvneri_min, nee_median = i.nee_median)]
    stopifnot(all(d$valid_windows %between% c(6, 12)), all(d$mvneri_min <= d$mvneri_median))
    dap_aligned <- dap[database == code][match(d$id, id)]
    clinical_aligned <- clinical[database == code][match(d$id, id)]
    stopifnot(all(dap_aligned$trajectory == d$trajectory))
    for (field in pressure) set(d, j = field, value = dap_aligned[[field]])
    for (field in additional) set(d, j = field, value = clinical_aligned[[field]])
    d
  }))
  totals <- full[, .(n = .N, known_icu = sum(!is.na(icu_death)), icu = sum(icu_death, na.rm = TRUE),
                     known_hospital = sum(!is.na(hosp_death)), hospital = sum(hosp_death, na.rm = TRUE), windows = sum(valid_windows)), by = database]
  stopifnot(all(totals$n == unname(expected)), all(totals$icu == c(1363L, 186L, 349L)),
            all(totals$known_hospital == c(4863L, 605L, 0L)), all(totals$hospital == c(1616L, 239L, 0L)),
            all(totals$windows == c(54132L, 6024L, 20711L)))
  cols <- c("variable", "label", "section", "type", "digits")
  v8_stats <- readLines(file.path(prepared, "scripts/08_tables_RStudio.R"))
  first <- match(TRUE, startsWith(v8_stats, "fmtp<-"))
  last <- match(TRUE, startsWith(v8_stats, "t1<-"))
  stopifnot(is.finite(first), is.finite(last), first < last)
  eval(parse(text = v8_stats[first:(last - 1L)]), environment())
  for (i in seq_along(db_keys)) {
    db <- short[[db_keys[i]]]
    order <- rows[table_number == i]
    wanted <- merge(order[, .(variable, label, position)], spec[, .(variable, section, type, digits)], by = "variable", all.x = TRUE, sort = FALSE)
    stopifnot(all(is.na(wanted$type) == (wanted$variable %in% extra)))
    wanted[variable %in% extra, `:=`(section = "Additional characteristics", type = "binary", digits = 1L)]
    setorder(wanted, position)
    d <- full[database == db]
    tab <- maketable(d, "trajectory", class_levels, paste0("Table S", i), wanted[, ..cols])
    tab <- merge(order[, .(variable, Characteristic = label, position)], tab, by = "Characteristic", all.x = TRUE, sort = FALSE)
    stopifnot(nrow(tab) == nrow(order))
    for (field in additional) for (cls in class_levels) {
      observed <- d[trajectory == cls, get(field)]
      observed <- observed[!is.na(observed)]
      cell <- if (length(observed)) sprintf("%d/%d (%.1f)", sum(observed), length(observed), 100 * mean(observed)) else "—"
      set(tab, i = which(tab$variable == field), j = cls, value = cell)
    }
    setorder(tab, position)
    fwrite(tab, file.path(work, "audit", paste0("Table_S", i, "_statistics.csv")), bom = TRUE, na = "—")
  }
  fwrite(full[, .N, by = .(database, trajectory)][order(database, trajectory)], file.path(work, "audit/class_counts.csv"))
  fwrite(totals, file.path(work, "audit/cohort_checks.csv"))
  fwrite(rbindlist(tests), file.path(work, "audit/statistical_tests.csv"))
  fwrite(rbindlist(missing), file.path(work, "audit/observed_denominators.csv"))
  coverage <- full[, lapply(.SD, function(x) sprintf("%d/%d", sum(x == 1, na.rm = TRUE), sum(!is.na(x)))),
                   by = .(database, trajectory), .SDcols = extra]
  fwrite(coverage, file.path(work, "audit/added_variables_used_counts.csv"))
  writeLines("Underlying clinical extract and verified DAP sources were joined", file.path(work, "audit/source_status.txt"))
  cat("S1-S3 completed in RStudio\n")
})
