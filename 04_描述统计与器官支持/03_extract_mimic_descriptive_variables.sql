SET threads=4; SET memory_limit='4GB';
CREATE TEMP TABLE cohort AS SELECT c.stay_id AS id,c.subject_id,c.hadm_id,c.tv::TIMESTAMP AS tv,i.intime,i.outtime,a.admittime,a.dischtime,a.deathtime,
 c.tv::TIMESTAMP + c.followup_h * INTERVAL '1 hour' AS observation_end,
 p.class AS class_number,b.age,b.gender,b.sofa_non_cv,b.sofa_resp,b.sofa_coag,b.sofa_liver,b.sofa_cns,b.sofa_renal,
 b.lactate_max_soi24 AS baseline_lactate,b.charlson,b.infection_site,b.fluid_balance_ml,
 o.icu_death,o.hosp_death,o.vent_24h,o.steroid_24h,o.crrt_24h,
 w.weight_admit AS weight_kg,h.height AS height_cm,s.sapsii,sf.sofa AS sofa_first_day,
 ch.myocardial_infarct,ch.congestive_heart_failure,ch.cerebrovascular_disease,ch.chronic_pulmonary_disease,ch.renal_disease,
 greatest(ch.diabetes_without_cc,ch.diabetes_with_cc) AS diabetes,greatest(ch.mild_liver_disease,ch.severe_liver_disease) AS liver_disease,
 greatest(ch.malignant_cancer,ch.metastatic_solid_tumor) AS cancer,
 c.w_valid_n AS valid_windows,c.tv_drug,
 date_diff('second',i.intime,c.tv::TIMESTAMP)/3600.0 AS icu_to_tv_h
FROM read_csv_auto('/path/to/VNERi/数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/main_cohort.csv') c
JOIN read_csv_auto('/path/to/VNERi/数据和代码/model4871_refresh_20261018/inputs/posterior_ng6_4871.csv') p USING(stay_id)
LEFT JOIN read_csv_auto('/path/to/VNERi/数据和代码/tv_extraction_mimiciv_v1.0_results/baseline.csv') b USING(stay_id)
LEFT JOIN read_csv_auto('/path/to/VNERi/数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv') o USING(stay_id)
LEFT JOIN mimiciv_icu.icustays i USING(stay_id)
LEFT JOIN mimiciv_hosp.admissions a ON a.hadm_id=c.hadm_id
LEFT JOIN mimiciv_derived.first_day_weight w USING(stay_id)
LEFT JOIN mimiciv_derived.first_day_height h USING(stay_id)
LEFT JOIN mimiciv_derived.sapsii s USING(stay_id)
LEFT JOIN mimiciv_derived.first_day_sofa sf USING(stay_id)
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id=c.hadm_id;
COPY (SELECT * FROM cohort) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/mimic_core.csv' (HEADER);
COPY (SELECT c.id,ce.charttime,CASE WHEN m.variable='temp_f' THEN 'temp' ELSE m.variable END AS variable,CASE WHEN m.variable='temp_f' THEN (ce.valuenum-32)/1.8 ELSE ce.valuenum END AS value,m.priority FROM cohort c JOIN mimiciv_icu.chartevents ce ON ce.stay_id=c.id JOIN (VALUES (220045,'hr',0),(220050,'sbp',0),(225309,'sbp',0),(220179,'sbp',1),(220051,'dap',0),(225310,'dap',0),(220180,'dap',1),(220052,'map',0),(225312,'map',0),(220181,'map',1),(220210,'rr',0),(224690,'rr',0),(223761,'temp_f',0),(223762,'temp',0),(220277,'spo2',0)) m(itemid,variable,priority) USING(itemid) WHERE ce.charttime>=c.tv AND ce.charttime<c.observation_end AND isfinite(ce.valuenum)) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/mimic_vitals.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.complete_blood_count l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES ('wbc',l.wbc*1),('hgb',l.hemoglobin*10),('hct',l.hematocrit*1),('platelet',l.platelet*1)) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value) UNION ALL SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.chemistry l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES ('creatinine',l.creatinine*88.4),('urea',l.bun*0.357),('albumin',l.albumin*10),('glucose',l.glucose*0.0555000555000555),('sodium',l.sodium*1),('potassium',l.potassium*1),('chloride',l.chloride*1),('bicarbonate',l.bicarbonate*1),('calcium',l.calcium*0.2495)) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value) UNION ALL SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.enzyme l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES ('bilirubin',l.bilirubin_total*17.1),('alt',l.alt*1),('ast',l.ast*1)) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value) UNION ALL SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.coagulation l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES ('inr',l.inr*1)) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value) UNION ALL SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.bg l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES ('lactate',l.lactate*1)) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value)) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/mimic_labs.parquet' (FORMAT PARQUET,COMPRESSION ZSTD);
