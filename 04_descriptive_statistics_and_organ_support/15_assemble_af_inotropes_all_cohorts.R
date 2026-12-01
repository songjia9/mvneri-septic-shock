local({
  stopifnot(Sys.getenv("RSTUDIO") == "1")
  suppressPackageStartupMessages(library(data.table))
  root <- "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/更新附表S1-S3"
  extract <- function(name) fread(file.path(root, "private", paste0(name, ".csv")))

  mimic <- extract("mimic_rhythm")
  stopifnot(nrow(mimic) > 0L, all(!is.na(mimic$rhythm)))
  mimic <- mimic[, .(af_24h = as.integer(any(rhythm == "af (atrial fibrillation)"))), by = id]

  hirid <- extract("hirid_rhythm")
  stopifnot(nrow(hirid) > 0L, all(hirid$rhythm %in% 1:16 | is.na(hirid$rhythm)))
  # Code 4 is labeled Atrial fibrillation and code 10 Vhfli (Vorhofflimmern).
  hirid <- hirid[rhythm %in% 1:15, .(af_24h = as.integer(any(rhythm %in% c(4L, 10L)))), by = id]

  # No rhythm entries were found in the archived or complete eICU nurse charting/assessment extracts.
  stopifnot(all(vapply(c("eicu_rhythm", "eicu_full_rhythm", "eicu_assessment_rhythm"), function(x) nrow(extract(x)) == 0L, logical(1))))
  eicu <- extract("eicu_diagnosis_af")
  setnames(eicu, "af", "af_24h")

  af <- list(mimic = mimic, eicu = eicu, hirid = hirid)
  cohorts <- c(mimic = 4863L, eicu = 609L, hirid = 1877L)
  full <- rbindlist(lapply(names(cohorts), function(db) {
    drug <- extract(paste0(db, "_drugs"))
    stopifnot(nrow(drug) == cohorts[[db]], !anyDuplicated(drug$id), !anyDuplicated(af[[db]]$id),
              all(af[[db]]$id %in% drug$id), all(is.na(drug$dob) | drug$dob %in% 0:1),
              all(is.na(drug$mil) | drug$mil %in% 0:1))
    setnames(drug, c("dob", "mil"), c("dobutamine_24h", "milrinone_24h"))
    drug[, database := db]
    drug[af[[db]], on = "id", af_24h := i.af_24h]
    drug
  }))
  sources <- full[, .(cohort = .N, known = sum(!is.na(af_24h)), atrial_fibrillation = sum(af_24h, na.rm = TRUE)), by = database]
  sources[, source := ifelse(database == "eicu", "ICU diagnosis", "rhythm charting")]
  fwrite(sources, file.path(root, "audit/af_sources.csv"))
  fwrite(full, file.path(root, "private/ascertained_af_inotropes.csv"), na = "")
  print(sources)
})
