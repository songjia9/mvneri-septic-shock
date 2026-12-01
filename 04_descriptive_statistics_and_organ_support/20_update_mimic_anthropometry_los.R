# Shared, descriptive-only replacement rules; no changes to dose or model input files.
apply_mimic_descriptive_update <- function(dat, source) {
  stopifnot(nrow(dat)==4871L,!anyDuplicated(dat$id),
            nrow(source)==4871L,!anyDuplicated(source$stay_id),setequal(dat$id,source$stay_id))
  z <- data.table::copy(source)[match(dat$id,stay_id)]
  stopifnot(identical(as.integer(dat$id),as.integer(z$stay_id)))
  z[,weight_kg:=data.table::fifelse(is.finite(weight_kg_raw)&weight_kg_raw>0&weight_kg_raw<=300&
                                     investigator_rejected_weight==0,weight_kg_raw,NA_real_)]
  z[,height_cm:=data.table::fifelse(is.finite(height_cm_raw)&height_cm_raw>=80&height_cm_raw<=250,
                                   height_cm_raw,NA_real_)]
  z[,bmi_raw:=weight_kg/(height_cm/100)^2]
  z[,bmi:=data.table::fifelse(is.finite(bmi_raw)&bmi_raw>=10&bmi_raw<=80,bmi_raw,NA_real_)]
  z[,hosp_los_days:=data.table::fifelse(is.finite(hospital_los_days_raw)&hospital_los_days_raw>=0,
                                      hospital_los_days_raw,NA_real_)]
  stopifnot(sum(is.finite(z$weight_kg))==4869L,sum(is.finite(z$bmi))==3984L,
            sum(is.finite(z$hosp_los_days))==4864L)
  ans <- data.table::copy(dat)
  for(v in c('weight_kg','bmi','hosp_los_days'))ans[,(v):=z[[v]]]
  if('height_cm' %in% names(ans))ans[,height_cm:=z$height_cm]
  list(data=ans,audit=z)
}
