local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages(library(data.table))
  model <- "修改_1/R1-M2_三库统一有效在药窗_LCMM"
  release <- file.path(model, "V8对齐图表/更新附表S1-S3")
  original <- "修改_1/R1-M2_mVNERi三库重算"
  extension <- "修改_1/R1-M2_eICU_120分钟前值延续"
  audit <- file.path(release, "audit")
  scratch <- tempfile("dap_source_", tmpdir = file.path(release, "private"))
  stopifnot(dir.create(scratch, mode = "0700"))
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)

  sql <- readLines("修改_1/R1-M2_输注时长配对审核/mimic.sql")
  last <- which(startsWith(sql, "CREATE TEMP TABLE last_hr AS"))
  stopifnot(length(last) == 1L)
  selected <- file.path(scratch, "mimic_source.csv")
  writeLines(c(sql[seq_len(last - 1L)],
    paste0("COPY (SELECT v.stay_id AS id,v.hour, CASE WHEN count(*) FILTER(WHERE itemid IN (220051,225310))>0 ",
           "THEN 'arterial' WHEN count(*) FILTER(WHERE itemid=220180)>0 THEN 'cuff' END AS dap_source_on ",
           "FROM v SEMI JOIN prior u ON u.stay_id=v.stay_id AND u.hour=v.hour AND v.sec>=u.s AND v.sec<u.e ",
           "GROUP BY v.stay_id,v.hour) TO '", selected, "' (HEADER);")), file.path(scratch, "mimic.sql"))
  stopifnot(system2("/opt/homebrew/bin/duckdb", c("-bail", "-readonly", "/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db",
           "-f", shQuote(file.path(scratch, "mimic.sql")))) == 0L)
  mimic_source <- fread(selected, na.strings = "")

  block <- function(lines, start, end) {
    marks <- lapply(c(start, end), function(prefix) which(startsWith(lines, prefix)))
    stopifnot(lengths(marks) == 1L, marks[[1L]] < marks[[2L]])
    lines[marks[[1L]]:(marks[[2L]] - 1L)]
  }
  insert_before <- function(lines, prefix, addition) {
    i <- which(startsWith(lines, prefix))
    stopifnot(length(i) == 1L)
    append(lines, addition, after = i - 1L)
  }
  add_source <- function(lines, prefix, field) {
    i <- which(startsWith(lines, prefix))
    stopifnot(length(i) == 1L)
    lines[i] <- paste0(lines[i], sprintf(" %s=if(any(item=='art')) 'arterial' else if(any(item=='nip')) 'cuff' else NA_character_,", field))
    lines
  }
  setup <- function(lines) {
    definitions <- block(lines, "suppressPackageStartupMessages", "  z[, t:=hour%/%2L+1L]")
    definitions <- add_source(definitions, "  va <- v[unique(hit$xid)", "dap_source_on")
    definitions <- add_source(definitions, "   .(dap_off=if(any(item", "dap_source_off")
    c(definitions,
      "  z[, dap_source := fcase(tested_on, dap_source_on, tested_off, dap_source_off, default=NA_character_)]",
      "  z[, .(id, hour, dap_source, dap_use, hr_use, nee_eff, obs_sec, mVNERi, state)]",
      "}")
  }
  original_code <- readLines(file.path(original, "recalculate.R"))
  extension_code <- readLines(file.path(extension, "compare.R"))
  run <- function(lines) eval(parse(text = lines), envir = parent.frame())
  run(setup(original_code))
  m <- block(original_code, 'm <- f("mimic_hours.csv")', 'cat("MIMIC done.')
  m <- insert_before(m, "M <- make(", 'm[mimic_source, on=.(id,hour), dap_source_on := i.dap_source_on]')
  run(m)
  run(original_code[startsWith(original_code, "grid <- function(")])
  run(block(original_code, "# HiRID:", 'cat("HiRID done.'))
  run(setup(extension_code))
  eicu_code <- block(extension_code, "grid <- function(", "load_paired <- function(")
  eicu_code <- add_source(eicu_code, "vf <- ev[is.finite(val)", "dap_source_on")
  eicu_code <- insert_before(eicu_code, "E0 <- eevt[", 'E0[io, on=.(id,hour), dap_source_on := i.dap_source_on]')
  run(eicu_code)

  answers <- list(`MIMIC-IV` = M, eICU = E, HiRID = H)
  short <- c(`MIMIC-IV` = "mimic", eICU = "eicu", HiRID = "hirid")
  expected <- c(`MIMIC-IV` = 4863L, eICU = 609L, HiRID = 1877L)
  identifiers <- rbindlist(lapply(names(answers), function(db) {
    file_root <- if (db == "eICU") extension else original
    stored <- fread(file.path(file_root, "private", paste0(db, "_hourly.csv")),
                    select = c("id", "hour", "dap_use", "hr_use", "nee_eff", "obs_sec", "mVNERi", "state"))
    post <- fread(file.path(model, "private", paste0(db, "_posterior.csv")), select = c("id", "display"))
    x <- answers[[db]][id %in% post$id]
    stored <- stored[id %in% post$id]
    setorder(x, id, hour)
    setorder(stored, id, hour)
    stopifnot(nrow(post) == expected[[db]], !anyDuplicated(post$id), nrow(x) == nrow(stored),
              nrow(x) == 24L * nrow(post), isTRUE(all.equal(x[, names(stored), with = FALSE], stored, tolerance = 1e-9)),
              all(is.finite(x$mVNERi) == (x$dap_source %chin% c("arterial", "cuff"))))
    x <- x[is.finite(mVNERi)]
    stored_windows <- fread(file.path(model, "private", paste0(db, "_LCMM_input.csv")), select = c("id", "t", "value"))
    paired <- x[, .(value = median(mVNERi)), keyby = .(id, t = hour %/% 2L + 1L)]
    setorder(stored_windows, id, t)
    stopifnot(isTRUE(all.equal(paired, stored_windows, tolerance = 1e-9, check.attributes = FALSE)))
    person <- x[, .(arterial_hours = sum(dap_source == "arterial"), cuff_hours = sum(dap_source == "cuff")), by = id]
    stopifnot(setequal(person$id, post$id))
    person[post, on = "id", `:=`(database = short[[db]], trajectory = paste0("C", i.display))]
    cat(db, ": hourly inputs and window medians reproduced for", nrow(post), "patients\n")
    person
  }))
  identifiers[, `:=`(dap_arterial_only = as.integer(arterial_hours > 0 & cuff_hours == 0),
                      dap_cuff_only = as.integer(cuff_hours > 0 & arterial_hours == 0),
                      dap_both = as.integer(arterial_hours > 0 & cuff_hours > 0))]
  stopifnot(identifiers[, all(dap_arterial_only + dap_cuff_only + dap_both == 1L)])
  counts <- identifiers[, .(n = .N, arterial_only = sum(dap_arterial_only), cuff_only = sum(dap_cuff_only),
                            both = sum(dap_both), any_arterial = sum(arterial_hours > 0), any_cuff = sum(cuff_hours > 0),
                            arterial_hours = sum(arterial_hours), cuff_hours = sum(cuff_hours)), by = .(database, trajectory)]
  setorder(counts, database, trajectory)
  fwrite(identifiers, file.path(release, "private/dap_source_by_stay.csv"))
  fwrite(counts, file.path(audit, "DAP_sources_used_by_trajectory.csv"))
  cat("DAP source audit complete\n")
})
