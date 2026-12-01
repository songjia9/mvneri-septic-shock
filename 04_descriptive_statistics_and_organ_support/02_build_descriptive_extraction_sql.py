from pathlib import Path
import json,csv
R=Path('/path/to/VNERi');D=R/'数据和代码';W=D/'table_expansion_20261031';F=D/'model4871_refresh_20261018';M=D/'septic_shock_mimiciv';E=D/'eicu_external_validation/orders_2237_shock72_io_external_ng6';P=D/'tv_extraction_mimiciv_v1.0_results'
def csvread(p):return f"read_csv_auto('{p}')"
def save_sql(name,s): (W/'scripts'/name).write_text(s)
def copy(q,name):return f"COPY ({q}) TO '{W/'private'/name}' (HEADER);\n"
# Existing definitions are retained; new raw values are restricted to tv through observed exit/death, capped at 24 h.
core=f"""SELECT c.stay_id AS id,c.subject_id,c.hadm_id,c.tv::TIMESTAMP AS tv,i.intime,i.outtime,a.admittime,a.dischtime,a.deathtime,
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
FROM {csvread(M/'stage11_missingness_robustness_v1/corrected/main_cohort.csv')} c
JOIN {csvread(F/'inputs/posterior_ng6_4871.csv')} p USING(stay_id)
LEFT JOIN {csvread(P/'baseline.csv')} b USING(stay_id)
LEFT JOIN {csvread(P/'outcomes.csv')} o USING(stay_id)
LEFT JOIN mimiciv_icu.icustays i USING(stay_id)
LEFT JOIN mimiciv_hosp.admissions a ON a.hadm_id=c.hadm_id
LEFT JOIN mimiciv_derived.first_day_weight w USING(stay_id)
LEFT JOIN mimiciv_derived.first_day_height h USING(stay_id)
LEFT JOIN mimiciv_derived.sapsii s USING(stay_id)
LEFT JOIN mimiciv_derived.first_day_sofa sf USING(stay_id)
LEFT JOIN mimiciv_derived.charlson ch ON ch.hadm_id=c.hadm_id"""
s="SET threads=4; SET memory_limit='4GB';\nCREATE TEMP TABLE cohort AS "+core+";\n"+copy('SELECT * FROM cohort','mimic_core.csv')
# raw d_items labels verified on this database; include both arterial BP sets.
items={220045:('hr',0),220050:('sbp',0),225309:('sbp',0),220179:('sbp',1),220051:('dap',0),225310:('dap',0),220180:('dap',1),220052:('map',0),225312:('map',0),220181:('map',1),220210:('rr',0),224690:('rr',0),223761:('temp_f',0),223762:('temp',0),220277:('spo2',0)}
vals=','.join(f"({i},'{v}',{pr})" for i,(v,pr) in items.items())
q=f"SELECT c.id,ce.charttime,CASE WHEN m.variable='temp_f' THEN 'temp' ELSE m.variable END AS variable,CASE WHEN m.variable='temp_f' THEN (ce.valuenum-32)/1.8 ELSE ce.valuenum END AS value,m.priority FROM cohort c JOIN mimiciv_icu.chartevents ce ON ce.stay_id=c.id JOIN (VALUES {vals}) m(itemid,variable,priority) USING(itemid) WHERE ce.charttime>=c.tv AND ce.charttime<c.observation_end AND isfinite(ce.valuenum)"
s+=f"COPY ({q}) TO '{W/'private/mimic_vitals.parquet'}' (FORMAT PARQUET, COMPRESSION ZSTD);\n"
# Long-form laboratory extraction. All source derived fields retain original units here; convert once below.
labdef=[('wbc','complete_blood_count','wbc',1,'max'),('hgb','complete_blood_count','hemoglobin',10,'min'),('hct','complete_blood_count','hematocrit',1,'min'),('platelet','complete_blood_count','platelet',1,'min'),('creatinine','chemistry','creatinine',88.4,'max'),('urea','chemistry','bun',0.357,'max'),('albumin','chemistry','albumin',10,'min'),('glucose','chemistry','glucose',1/18.018,'max'),('sodium','chemistry','sodium',1,'max'),('potassium','chemistry','potassium',1,'max'),('chloride','chemistry','chloride',1,'min'),('bicarbonate','chemistry','bicarbonate',1,'min'),('calcium','chemistry','calcium',0.2495,'min'),('bilirubin','enzyme','bilirubin_total',17.1,'max'),('alt','enzyme','alt',1,'max'),('ast','enzyme','ast',1,'max'),('inr','coagulation','inr',1,'max'),('lactate','bg','lactate',1,'max')]
queries=[]
for table in dict.fromkeys(v[1] for v in labdef):
 ds=[v for v in labdef if v[1]==table];values=','.join(f"('{v}',l.{col}*{factor})" for v,t,col,factor,agg in ds)
 queries.append(f"SELECT c.id,l.charttime,m.variable,m.value FROM cohort c JOIN mimiciv_derived.{table} l ON l.subject_id=c.subject_id AND (l.hadm_id=c.hadm_id OR l.hadm_id IS NULL) CROSS JOIN LATERAL (VALUES {values}) m(variable,value) WHERE l.charttime>=c.tv AND l.charttime<c.observation_end AND isfinite(m.value)")
s+=f"COPY ({' UNION ALL '.join(queries)}) TO '{W/'private/mimic_labs.parquet'}' (FORMAT PARQUET,COMPRESSION ZSTD);\n"
save_sql('03_mimic_extract.sql',s)
# eICU core and point observations.
core=f"SELECT t.*,t.patientunitstayid AS id,least(t.tv_offset+1440,t.unitdischargeoffset) AS observation_end,p.admissionweight AS weight_kg,p.admissionheight AS height_cm,b.sofa_non_cv,b.baseline_lactate,b.infection_site,b.resp AS sofa_resp,b.coag AS sofa_coag,b.liver AS sofa_liver,b.cns AS sofa_cns,b.renal AS sofa_renal,post.class AS class_number FROM {csvread(F/'eicu/trajectory_eligible.csv')} t LEFT JOIN patient p USING(patientunitstayid) LEFT JOIN {csvread(F/'eicu/landmark_covariates_976.csv')} b USING(patientunitstayid) JOIN {csvread(F/'eicu/frozen_posterior_ng6.csv')} post ON post.stay_id=t.patientunitstayid"
s="SET threads=4; SET memory_limit='4GB';\nCREATE TEMP TABLE cohort AS "+core+";\n"+copy('SELECT * FROM cohort','eicu_core.csv')
vals=','.join(f"('{var}',v.{col},0)" for var,col in [('hr','heartrate'),('sbp','systemicsystolic'),('dap','systemicdiastolic'),('map','systemicmean'),('temp','temperature'),('spo2','sao2'),('rr','respiration')])
q=f"SELECT c.id,v.observationoffset::DOUBLE AS charttime,m.variable,m.value,m.priority FROM cohort c JOIN vitalPeriodic v USING(patientunitstayid) CROSS JOIN LATERAL (VALUES {vals}) m(variable,value,priority) WHERE v.observationoffset>=c.tv_offset AND v.observationoffset<c.observation_end AND isfinite(m.value)"
q+=f" UNION ALL SELECT c.id,v.observationoffset::DOUBLE AS charttime,m.variable,m.value,1 AS priority FROM cohort c JOIN read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/vitalAperiodic.csv.gz') v USING(patientunitstayid) CROSS JOIN LATERAL (VALUES ('sbp',v.noninvasivesystolic),('dap',v.noninvasivediastolic),('map',v.noninvasivemean)) m(variable,value) WHERE v.observationoffset>=c.tv_offset AND v.observationoffset<c.observation_end AND isfinite(m.value)"
s+=f"COPY ({q}) TO '{W/'private/eicu_vitals.parquet'}' (FORMAT PARQUET,COMPRESSION ZSTD);\n"
enames={'wbc':'WBC x 1000','hgb':'Hgb','hct':'Hct','platelet':'platelets x 1000','creatinine':'creatinine','urea':'BUN','albumin':'albumin','glucose':'glucose','sodium':'sodium','potassium':'potassium','chloride':'chloride','bicarbonate':'bicarbonate','calcium':'calcium','bilirubin':'total bilirubin','alt':'ALT (SGPT)','ast':'AST (SGOT)','inr':'PT - INR','lactate':'lactate'}
vals=','.join(f"('{enames[v]}','{v}',{factor})" for v,t,col,factor,agg in labdef)
q=f"SELECT c.id,l.labresultoffset AS charttime,m.variable,l.labresult*m.factor AS value,l.labmeasurenamesystem AS unit FROM cohort c JOIN lab l USING(patientunitstayid) JOIN (VALUES {vals}) m(labname,variable,factor) USING(labname) WHERE l.labresultoffset>=c.tv_offset AND l.labresultoffset<c.observation_end AND isfinite(l.labresult)"
s+=f"COPY ({q}) TO '{W/'private/eicu_labs.parquet'}' (FORMAT PARQUET,COMPRESSION ZSTD);\n"
# Treatment extraction is maintained separately in 05_treatments.sql.
save_sql('04_eicu_extract.sql',s)
(W/'audit/laboratory_definitions.json').write_text(json.dumps([dict(variable=v,mimic_table=t,mimic_column=c,conversion_from_mimic_eicu=f,aggregation=a,eicu_labname=enames[v]) for v,t,c,f,a in labdef],indent=2))
print('Created cohort-locked MIMIC and eICU read-only extraction scripts.')
