-- eICU landmark covariates aligned with the available MIMIC terms.
-- Source extraction and raw eICU databases are read only. SAPS II and
-- validated pre-tv fluid balance are unavailable. The local e_comorbid
-- "charlson" column is a simple binary-condition sum including hypertension,
-- so it is deliberately NOT used as the standard Charlson index.
ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS eicu (READ_ONLY);

COPY (
WITH cohort AS (
  SELECT CAST(patientunitstayid AS BIGINT) patientunitstayid,
    uniquepid, CAST(t0_min AS DOUBLE) t0_min,
    CAST(tv_offset AS DOUBLE) tv_offset,
    shock_inclusion_basis, CAST(landmark_in_icu AS INTEGER) landmark_in_icu,
    CAST(icu_death AS INTEGER) icu_death,
    TRY_CAST(hospital_death AS INTEGER) hospital_death,
    CAST(unitdischargeoffset AS DOUBLE) unitdischargeoffset,
    CAST(hospitaldischargeoffset AS DOUBLE) hospitaldischargeoffset,
    CAST(hospital_time_conflict AS INTEGER) hospital_time_conflict,
    CASE WHEN age='> 89' THEN 91.4 ELSE TRY_CAST(age AS DOUBLE) END age,
    gender
  FROM read_csv('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/trajectory_eligible.csv', header=true, all_varchar=true)
), sofa_candidates AS (
  SELECT c.patientunitstayid,s.hr,s.end_min,
    s.respiration_24h,s.coagulation_24h,s.liver_24h,s.cns_24h,s.renal_24h,
    s.missing_components,
    CASE WHEN s.respiration_24h IS NULL AND s.coagulation_24h IS NULL
              AND s.liver_24h IS NULL AND s.cns_24h IS NULL
              AND s.renal_24h IS NULL THEN NULL
         ELSE COALESCE(s.respiration_24h,0)+COALESCE(s.coagulation_24h,0)
              +COALESCE(s.liver_24h,0)+COALESCE(s.cns_24h,0)
              +COALESCE(s.renal_24h,0) END sofa_non_cv,
    ROW_NUMBER() OVER (PARTITION BY c.patientunitstayid
      ORDER BY ABS(s.end_min-c.tv_offset),
               CASE WHEN s.end_min<=c.tv_offset THEN 0 ELSE 1 END,
               s.end_min) rn
  FROM cohort c JOIN sofa_hourly s USING(patientunitstayid)
  WHERE s.end_min BETWEEN c.tv_offset-1440 AND c.tv_offset+60
), sofa_near AS (
  SELECT * FROM sofa_candidates WHERE rn=1
), map_candidates AS (
  SELECT c.patientunitstayid,b.obs_min,b.map map_mmhg,
    ROW_NUMBER() OVER (PARTITION BY c.patientunitstayid
      ORDER BY ABS(b.obs_min-c.tv_offset),
               CASE WHEN b.obs_min<=c.tv_offset THEN 0 ELSE 1 END,
               b.obs_min) rn
  FROM cohort c JOIN bp_observations b USING(patientunitstayid)
  WHERE b.obs_min BETWEEN c.tv_offset-1440 AND c.tv_offset+60
    AND b.map BETWEEN 20 AND 200
), map_near AS (
  SELECT * FROM map_candidates WHERE rn=1
), lactate AS (
  SELECT c.patientunitstayid,
    MAX(l.mmol_l) baseline_lactate,
    ARG_MAX(l.obs_min,l.mmol_l) baseline_lactate_time,
    COUNT(l.mmol_l) baseline_lactate_n
  FROM cohort c LEFT JOIN lactate_observations l
    ON l.patientunitstayid=c.patientunitstayid
   AND l.obs_min BETWEEN c.t0_min-1440 AND c.t0_min+1440
   AND l.obs_min<=c.tv_offset+1440
   AND l.mmol_l BETWEEN 0.1 AND 30
  GROUP BY 1
), dx_raw AS (
  SELECT c.patientunitstayid, LOWER(d.diagnosisstring) txt
  FROM cohort c JOIN eicu.diagnosis d USING(patientunitstayid)
  WHERE d.diagnosisoffset BETWEEN c.t0_min-2880
                              AND LEAST(c.t0_min+1440,c.tv_offset+60)
    AND d.diagnosisstring IS NOT NULL
), dx_flags AS (
  SELECT patientunitstayid,
    MAX(CAST(regexp_matches(txt,'pneumonia|empyema|pulmonary infection|lung infection|sepsis, pulmonary') AS INTEGER)) lung,
    MAX(CAST(regexp_matches(txt,'peritonitis|cholangitis|abdominal|intra.?abdom|diverticulitis|appendicitis|sepsis, gi') AS INTEGER)) abdominal,
    MAX(CAST(regexp_matches(txt,'urinary|urosepsis|pyelonephritis|cystitis|(^|[^a-z])uti([^a-z]|$)|sepsis, renal') AS INTEGER)) urinary,
    MAX(CAST(regexp_matches(txt,'bacteremia|septicemia|bloodstream|endocarditis') AS INTEGER)) bloodstream,
    MAX(CAST(regexp_matches(txt,'cellulitis|wound infection|soft tissue infection|meningitis|encephalitis|cutaneous') AS INTEGER)) other
  FROM dx_raw GROUP BY 1
), sites AS (
  SELECT c.patientunitstayid,
    CASE WHEN COALESCE(d.lung,0)=1 THEN 'lung'
         WHEN COALESCE(d.abdominal,0)=1 THEN 'abdominal'
         WHEN COALESCE(d.urinary,0)=1 THEN 'urinary'
         WHEN COALESCE(d.bloodstream,0)=1 THEN 'bloodstream'
         WHEN COALESCE(d.other,0)=1 THEN 'other'
         ELSE NULL END diagnosis_site,
    CASE WHEN c.tv_offset+60<0 THEN NULL
         WHEN regexp_matches(lower(coalesce(p.apacheadmissiondx,'')),
                 'sepsis, pulmonary|pneumonia|empyema') THEN 'lung'
         WHEN regexp_matches(lower(coalesce(p.apacheadmissiondx,'')),
                 'sepsis, gi|peritonitis|cholangitis|abdominal|intra.?abdom') THEN 'abdominal'
         WHEN regexp_matches(lower(coalesce(p.apacheadmissiondx,'')),
                 'sepsis, renal|urinary|urosepsis|pyelonephritis|cystitis|(^|[^a-z])uti([^a-z]|$)') THEN 'urinary'
         WHEN regexp_matches(lower(coalesce(p.apacheadmissiondx,'')),
                 'bacteremia|septicemia|bloodstream|endocarditis') THEN 'bloodstream'
         WHEN regexp_matches(lower(coalesce(p.apacheadmissiondx,'')),
                 'sepsis, cutaneous|cellulitis|soft tissue infection|meningitis|encephalitis') THEN 'other'
         ELSE NULL END admission_site
  FROM cohort c LEFT JOIN dx_flags d USING(patientunitstayid)
  JOIN eicu.patient p USING(patientunitstayid)
)
SELECT c.*,s.sofa_non_cv,s.end_min sofa_time,
  s.respiration_24h resp,s.coagulation_24h coag,
  s.liver_24h liver,s.cns_24h cns,s.renal_24h renal,
  s.missing_components sofa_missing_components,
  m.map_mmhg,m.obs_min map_time,
  l.baseline_lactate,l.baseline_lactate_time,l.baseline_lactate_n,
  COALESCE(site.diagnosis_site,site.admission_site,'unknown') infection_site,
  CASE WHEN site.diagnosis_site IS NOT NULL THEN 'diagnosis_before_tv_plus_1h'
       WHEN site.admission_site IS NOT NULL THEN 'apache_admission_dx'
       ELSE 'unknown' END infection_site_source
FROM cohort c LEFT JOIN sofa_near s USING(patientunitstayid)
LEFT JOIN map_near m USING(patientunitstayid)
LEFT JOIN lactate l USING(patientunitstayid)
LEFT JOIN sites site USING(patientunitstayid)
ORDER BY c.patientunitstayid
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/landmark_covariates_976.csv'
  (HEADER, DELIMITER ',');
