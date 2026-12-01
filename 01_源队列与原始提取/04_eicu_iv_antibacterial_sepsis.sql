-- eICU-CRD v2.0 | sepsis-3 + septic shock, DuckDB draft v2_iv
-- Run from /path/to/VNERi with an in-memory DuckDB connection:
--   duckdb :memory: -f '数据和代码/eicu_external_validation/sql/eicu_sepsis3_shock_v2_iv.sql'
-- Source database is attached READ_ONLY. The IV-route revision is described
-- in ../results/eicu_sepsis_shock_v2_iv_run_audit.md.
-- Unit: patientunitstayid (one ICU-unit stay); no first-ICU filter at this stage.
-- All times are minutes relative to ICU-unit admission. T0 is the END of the first
-- qualifying SOFA hour, so hour 0 is reported as t0=60, not as t0=0.
-- Missing SOFA components are set to zero only for score summation; observed
-- component count and all six component scores are exported for audit.
-- The shock criterion reproduces the supplied septic_shock_eicu.zip: any positive
-- norepinephrine/epinephrine/dopamine/vasopressin record and lactate >2, each
-- independently in [sepsis t0-24h, t0+24h]. It does not establish simultaneous
-- infusion, MAP >=65, adequate fluids, or absence of hypovolemia.

ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS eicu (READ_ONLY);

CREATE TEMP TABLE adult AS
SELECT p.patientunitstayid, p.patienthealthsystemstayid,
       CASE WHEN trim(p.age) = '> 89' THEN 91.4
            ELSE COALESCE(TRY_CAST(NULLIF(trim(p.age), '') AS DOUBLE), 0) END AS age_years,
       p.unitdischargeoffset,
       COALESCE(NULLIF(p.admissionweight, 0), NULLIF(p.dischargeweight, 0)) AS recorded_weight_kg,
       CASE WHEN p.admissionweight BETWEEN 20 AND 300 THEN p.admissionweight
            WHEN p.dischargeweight BETWEEN 20 AND 300 THEN p.dischargeweight
            ELSE 80.0 END AS weight_kg,
       CASE WHEN p.admissionweight BETWEEN 20 AND 300 OR p.dischargeweight BETWEEN 20 AND 300
            THEN 0 ELSE 1 END AS weight_imputed_80kg,
       p.apacheadmissiondx
FROM eicu.patient p
WHERE CASE WHEN trim(p.age) = '> 89' THEN 91.4
           ELSE COALESCE(TRY_CAST(NULLIF(trim(p.age), '') AS DOUBLE), 0) END >= 18
  AND p.unitdischargeoffset >= 0;

-- Broad candidate-screen antibiotic list mirrors eicu-main antibiotic_eicu.
-- These are medication ORDERS, not verified administrations; cancelled and
-- topical orders are excluded. Candidate screening does not require IV route.
-- Unlike the source PostgreSQL code, drugordercancelled is BOOLEAN.
CREATE TEMP TABLE antibiotic AS
SELECT DISTINCT m.patientunitstayid,
       COALESCE(m.drugstartoffset, m.drugorderoffset) AS antibiotic_offset,
       m.medicationid, m.drugname, m.routeadmin
FROM eicu.medication m
JOIN adult a USING (patientunitstayid)
WHERE m.drugordercancelled IS FALSE
  AND m.dosage IS NOT NULL
  AND COALESCE(lower(m.routeadmin), '') NOT IN ('ou','os','od','au','as','ad','tp')
  AND NOT regexp_matches(COALESCE(lower(m.routeadmin), ''), 'eye|ear|topical|ophthal|otic')
  AND NOT regexp_matches(COALESCE(lower(m.drugname), ''),
                         'cream|gel|ophth|otic|desensitization|mupirocin|bacitracin')
  AND (m.drughiclseqno IN (
       3941,3938,3937,3935,6077,3940,3936,3942,3951,3953,3952,3963,
       3956,39531,3957,5886,35575,3946,3960,32900,3943,8738,33427,3965,
       3962,3948,3796,25040,3795,26808,26809,35282,13908,3972,22796,
       3998,35169,8949,3979,33772,3978,3992,3990,25953,6009,6012,
       3991,3983,6313,33094,3996,3995,8630,15717,13429,37769,26487,
       26488,13417,13426,3984,3985,18548,29980,6945,10246,37243,
       35848,10132,37021,4054,11254,23241,35075,4053,6447,6701,
       6702,112384,12383,12384,20690,25388,4042,37442,8466,10093,12090,35990,
       4035,4032,33290,4030,34362,17765,16926,4034,5887,3530,3532,39399,4033,
       4050,4051,4049,36242,21157,25673,4043,4045,4704,4014,4012,
       35908,36033,35229,4013,5263,4003,4015,4020,34503,6334,4071,
       4157,8259,4156,7779,4087,4089,6322,32986)
       OR regexp_matches(COALESCE(lower(m.drugname), ''),
         'amoxicill|ampicill|piperacill|tazobact|vancomycin|vancocin|cef[aiopu]|cephal|cephulac|azithromyc|clarithromyc|erythromyc|meropenem|merrem|imipenem|ertapenem|doripenem|ciproflox|levoflox|levaquin|moxiflox|metronidazole|flagyl|clindamyc|gentamicin|tobramycin|amikacin|doxycyclin|linezolid|daptomycin|trimethoprim|sulfamethoxazole|colistin|polymyxin|aztreonam|nafcillin|oxacillin|penicillin|rocephin'))
  AND COALESCE(m.drugstartoffset, m.drugorderoffset) IS NOT NULL;

-- Candidate-only broad union, corresponding to sepsis_basic_eicu in eicu-main.
CREATE TEMP TABLE sepsis_basic_eicu AS
SELECT DISTINCT patientunitstayid FROM (
  SELECT d.patientunitstayid FROM eicu.diagnosis d JOIN adult a USING (patientunitstayid)
   WHERE regexp_matches(COALESCE(lower(d.diagnosisstring), ''), 'sepsis|septic|infection|infectious')
  UNION ALL SELECT patientunitstayid FROM antibiotic
  UNION ALL
  SELECT t.patientunitstayid FROM eicu.treatment t JOIN adult a USING (patientunitstayid)
   WHERE regexp_matches(COALESCE(lower(t.treatmentstring), ''),
                        'infection|infectious|sepsis|septic|culture|antibiot|antibact|antimicrob|vanco|cillin|cyclin|xacin|mycin|penem|cef')
  UNION ALL
  SELECT patientunitstayid FROM adult
   WHERE regexp_matches(COALESCE(lower(apacheadmissiondx), ''), 'sepsis|septic|infection|infectious')
);

-- Actual collection time is preferred where microLab exists; treatment entries
-- are retained because the supplied eicu-main implementation uses them.
CREATE TEMP TABLE culture AS
SELECT DISTINCT ml.patientunitstayid, ml.culturetakenoffset AS culture_offset, 'microLab' AS culture_source
FROM eicu.microLab ml JOIN sepsis_basic_eicu b USING (patientunitstayid)
WHERE ml.culturetakenoffset IS NOT NULL
UNION
SELECT DISTINCT t.patientunitstayid, t.treatmentoffset, 'treatment'
FROM eicu.treatment t JOIN sepsis_basic_eicu b USING (patientunitstayid)
WHERE t.treatmentoffset IS NOT NULL
  AND (lower(t.treatmentstring) LIKE '%|cultures|%'
       OR lower(t.treatmentstring) LIKE '%tip cultured%');

CREATE TEMP TABLE abx_events AS
-- Diagnosis path 1 requires an explicit intravenous medication order.
-- Missing/ambiguous route, oral, enteral, IM, topical and other routes do not
-- qualify, even when the drug name or treatment text mentions an antibiotic.
-- eICU routeadmin is heterogeneous; Q0 identified IV/IVPB/IVP/IV Push,
-- Intravenous/INTRAVENOU/INTRAVEN, and PERIPH IV among antibiotic orders.
SELECT patientunitstayid, antibiotic_offset AS offset_min, 'medication' AS source
FROM antibiotic
WHERE regexp_matches(
  lower(trim(COALESCE(routeadmin, ''))),
  '^(iv(p(b)?)?([ /()._-]|$)|intraven|(periph|central|cosig) iv([ /()._-]|$))'
);

CREATE TEMP TABLE infection_anchor AS
WITH abx_culture AS (
  SELECT DISTINCT x.patientunitstayid,
         CASE WHEN x.offset_min <= c.culture_offset THEN x.offset_min ELSE c.culture_offset END AS anchor_min,
         'abx_culture' AS path
  FROM abx_events x JOIN culture c USING (patientunitstayid)
  WHERE (x.offset_min <= c.culture_offset AND c.culture_offset - x.offset_min <= 1440)
     OR (c.culture_offset < x.offset_min AND x.offset_min - c.culture_offset <= 4320)
), dx AS (
  SELECT d.patientunitstayid, d.diagnosisoffset AS anchor_min, 'diagnosis' AS path
  FROM eicu.diagnosis d JOIN sepsis_basic_eicu b USING (patientunitstayid)
  WHERE d.diagnosisoffset IS NOT NULL
    AND regexp_matches(COALESCE(lower(d.diagnosisstring), ''), 'sepsis|septic|infection|infectious')
    AND NOT regexp_matches(COALESCE(lower(d.diagnosisstring), ''),
                           'non[- ]?infectious|without infection|no evidence of infection')
  UNION
  SELECT a.patientunitstayid, 0, 'diagnosis'
  FROM adult a JOIN sepsis_basic_eicu b USING (patientunitstayid)
  WHERE regexp_matches(COALESCE(lower(a.apacheadmissiondx), ''), 'sepsis|septic|infection|infectious')
    AND NOT regexp_matches(COALESCE(lower(a.apacheadmissiondx), ''),
                           'non[- ]?infectious|without infection|no evidence of infection')
)
SELECT DISTINCT * FROM abx_culture
UNION SELECT DISTINCT * FROM dx;

-- Score only the ICU hours needed by at least one anchor. Score hour h represents
-- [60h,60(h+1)); the 24-hour SOFA at its end uses h and the 23 preceding bins.
CREATE TEMP TABLE score_grid AS
WITH bounds AS (
  SELECT i.patientunitstayid, a.unitdischargeoffset,
         GREATEST(0, CAST(FLOOR((MIN(i.anchor_min) - 2880) / 60.0) AS BIGINT) - 23) AS first_h,
         LEAST(CAST(CEIL(a.unitdischargeoffset / 60.0) AS BIGINT) - 1,
               CAST(FLOOR((MAX(i.anchor_min) + 1440) / 60.0) AS BIGINT)) AS last_h
  FROM infection_anchor i JOIN adult a USING (patientunitstayid)
  GROUP BY i.patientunitstayid, a.unitdischargeoffset
)
SELECT b.patientunitstayid, g.h AS hr,
       LEAST((g.h + 1) * 60, b.unitdischargeoffset) AS score_min
FROM bounds b, LATERAL generate_series(b.first_h, b.last_h) AS g(h);

CREATE TEMP TABLE fio2 AS
SELECT l.patientunitstayid, l.labresultoffset,
       CASE WHEN l.labresult BETWEEN 0.15 AND 1 THEN l.labresult
            WHEN l.labresult BETWEEN 15 AND 100 THEN l.labresult / 100.0 END AS fio2_frac
FROM eicu.lab l JOIN sepsis_basic_eicu b USING (patientunitstayid)
JOIN adult a USING (patientunitstayid)
WHERE lower(l.labname) = 'fio2' AND l.labresult IS NOT NULL
  AND l.labresultoffset BETWEEN 0 AND a.unitdischargeoffset;

CREATE TEMP TABLE pao2_pf AS
SELECT p.patientunitstayid, p.labresultoffset,
       p.labresult / f.fio2_frac AS pf_ratio,
       EXISTS (SELECT 1 FROM eicu.respiratoryCare rc
               WHERE rc.patientunitstayid = p.patientunitstayid
                 AND rc.ventstartoffset IS NOT NULL
                 AND rc.ventendoffset > rc.ventstartoffset
                 AND p.labresultoffset BETWEEN rc.ventstartoffset AND rc.ventendoffset) AS vent_support
FROM (SELECT l.patientunitstayid, l.labresultoffset, l.labresult
      FROM eicu.lab l JOIN sepsis_basic_eicu b USING (patientunitstayid)
      JOIN adult a USING (patientunitstayid)
      WHERE lower(l.labname) = 'pao2' AND l.labresult BETWEEN 20 AND 700
        AND l.labresultoffset BETWEEN 0 AND a.unitdischargeoffset) p
ASOF LEFT JOIN (SELECT * FROM fio2 WHERE fio2_frac BETWEEN 0.15 AND 1) f
  ON p.patientunitstayid = f.patientunitstayid AND p.labresultoffset >= f.labresultoffset
WHERE p.labresultoffset - f.labresultoffset BETWEEN 0 AND 240
  AND p.labresult / f.fio2_frac BETWEEN 20 AND 800;

-- Reference-dose strategy from eicu-main: explicit mcg/kg/min; mcg/min divided
-- by body weight; mL/h only if an active medication label states both
-- mg and a bag volume >=50 mL. Vial labels and unlabeled drugamount are not
-- accepted as bag concentrations. Unknown concentration remains NULL.
CREATE TEMP TABLE pressor AS
WITH raw AS (
  SELECT i.infusiondrugid, i.patientunitstayid, i.infusionoffset,
         lower(i.drugname) AS drugname_lc, TRY_CAST(i.drugrate AS DOUBLE) AS raw_rate,
         a.weight_kg, a.weight_imputed_80kg,
         CASE WHEN regexp_matches(lower(i.drugname), 'norepineph|noradrenalin|levophed') THEN 'norepinephrine'
              WHEN regexp_matches(lower(i.drugname), 'epineph|adrenalin') THEN 'epinephrine'
              WHEN regexp_matches(lower(i.drugname), 'dopamin') THEN 'dopamine'
              WHEN regexp_matches(lower(i.drugname), 'dobutamin') THEN 'dobutamine'
              WHEN regexp_matches(lower(i.drugname), 'vasopress') THEN 'vasopressin' END AS drug
  FROM eicu.infusionDrug i JOIN adult a USING (patientunitstayid)
  JOIN sepsis_basic_eicu b USING (patientunitstayid)
  WHERE i.infusionoffset IS NOT NULL AND TRY_CAST(i.drugrate AS DOUBLE) > 0
), named AS (SELECT * FROM raw WHERE drug IS NOT NULL),
matched AS (
  SELECT r.*, m.drugname AS matched_medication_name,
         TRY_CAST(regexp_extract(lower(m.drugname),
           '([0-9]+(?:\.[0-9]+)?)\s*mg.*?([0-9]+(?:\.[0-9]+)?)\s*ml', 1) AS DOUBLE) AS med_mg,
         TRY_CAST(regexp_extract(lower(m.drugname),
           '([0-9]+(?:\.[0-9]+)?)\s*mg.*?([0-9]+(?:\.[0-9]+)?)\s*ml', 2) AS DOUBLE) AS med_ml
  FROM named r
  LEFT JOIN LATERAL (
    SELECT m.drugname FROM eicu.medication m
    WHERE m.patientunitstayid = r.patientunitstayid
      AND m.drugordercancelled IS FALSE
      AND (lower(m.drugname) LIKE '%' || r.drug || '%'
           OR (r.drug='norepinephrine' AND regexp_matches(lower(m.drugname), 'levophed|noradrenalin'))
           OR (r.drug='epinephrine' AND lower(m.drugname) LIKE '%adrenalin%'))
      AND NOT (r.drug='epinephrine' AND regexp_matches(lower(m.drugname), 'norepinephrine|noradrenalin'))
      AND TRY_CAST(regexp_extract(lower(m.drugname),
          '([0-9]+(?:\.[0-9]+)?)\s*mg.*?([0-9]+(?:\.[0-9]+)?)\s*ml', 2) AS DOUBLE) >= 50
      AND COALESCE(m.drugstartoffset, m.drugorderoffset) <= r.infusionoffset
      AND COALESCE(m.drugstopoffset, r.infusionoffset) >= r.infusionoffset
    ORDER BY COALESCE(m.drugstartoffset, m.drugorderoffset) DESC, m.medicationid DESC
    LIMIT 1
  ) m ON TRUE
), dose AS (
  SELECT *,
         CASE WHEN drug='vasopressin' THEN NULL
              WHEN regexp_matches(drugname_lc, 'mcg/kg/min') THEN raw_rate
              WHEN regexp_matches(drugname_lc, 'mcg/kg/hr|mcg/kg/h') THEN raw_rate / 60.0
              WHEN regexp_matches(drugname_lc, 'mcg/min') THEN raw_rate / weight_kg
              WHEN regexp_matches(drugname_lc, 'mcg/hr|mcg/h') THEN raw_rate / (60.0 * weight_kg)
              WHEN regexp_matches(drugname_lc, 'mg/kg/min') THEN raw_rate * 1000.0
              WHEN regexp_matches(drugname_lc, 'mg/min') THEN raw_rate * 1000.0 / weight_kg
              WHEN regexp_matches(drugname_lc, 'mg/hr|mg/h') THEN raw_rate * 1000.0 / (60.0 * weight_kg)
              WHEN regexp_matches(drugname_lc, 'ml/hr|ml/h') AND med_mg > 0 AND med_ml >= 50
                THEN raw_rate * med_mg * 1000.0 / (med_ml * 60.0 * weight_kg)
              END AS dose_mcgkgmin
  FROM matched
)
SELECT infusiondrugid, patientunitstayid, infusionoffset, drug, drugname_lc,
       matched_medication_name,
       raw_rate, dose_mcgkgmin, weight_imputed_80kg,
       CASE WHEN drug='vasopressin' THEN 0 WHEN dose_mcgkgmin IS NULL THEN 1 ELSE 0 END AS dose_unknown,
       CASE WHEN drug='vasopressin' THEN 'vasopressin_exposure_only'
            WHEN regexp_matches(drugname_lc, 'ml/hr|ml/h') AND dose_mcgkgmin IS NOT NULL
            THEN 'ml_per_h_concentration' WHEN dose_mcgkgmin IS NOT NULL THEN 'explicit_unit'
            ELSE 'unknown_unit_or_concentration' END AS dose_source
FROM dose;

CREATE TEMP TABLE hour_evidence AS
WITH lh AS (
  SELECT l.patientunitstayid, CAST(FLOOR(l.labresultoffset / 60.0) AS BIGINT) AS hr,
         MIN(l.labresult) FILTER (WHERE lower(l.labname) = 'platelets x 1000' AND l.labresult BETWEEN 0 AND 2000) AS platelet,
         MAX(l.labresult) FILTER (WHERE lower(l.labname) = 'total bilirubin' AND l.labresult BETWEEN 0 AND 60) AS bilirubin,
         MAX(l.labresult) FILTER (WHERE lower(l.labname) = 'creatinine' AND l.labresult BETWEEN 0 AND 30) AS creatinine
  FROM eicu.lab l JOIN sepsis_basic_eicu b USING (patientunitstayid)
  JOIN adult a USING (patientunitstayid)
  WHERE lower(l.labname) IN ('platelets x 1000', 'total bilirubin', 'creatinine')
    AND l.labresultoffset BETWEEN 0 AND a.unitdischargeoffset
  GROUP BY 1,2
), rh AS (
  SELECT patientunitstayid, CAST(FLOOR(labresultoffset / 60.0) AS BIGINT) hr,
         MAX(CASE WHEN pf_ratio < 100 AND vent_support THEN 4
                  WHEN pf_ratio < 200 AND vent_support THEN 3
                  WHEN pf_ratio < 300 THEN 2 WHEN pf_ratio < 400 THEN 1 ELSE 0 END) AS resp_score
  FROM pao2_pf GROUP BY 1,2
), gh AS (
  SELECT n.patientunitstayid, CAST(FLOOR(n.nursingchartoffset / 60.0) AS BIGINT) hr,
         MIN(TRY_CAST(n.nursingchartvalue AS DOUBLE)) AS gcs
  FROM eicu.nurseCharting n JOIN sepsis_basic_eicu b USING (patientunitstayid)
  JOIN adult a USING (patientunitstayid)
  WHERE ((lower(n.nursingchartcelltypevallabel) = 'glasgow coma score'
          AND lower(n.nursingchartcelltypevalname) = 'gcs total')
         OR (lower(n.nursingchartcelltypevallabel) = 'score (glasgow coma scale)'
             AND lower(n.nursingchartcelltypevalname) = 'value'))
    AND TRY_CAST(n.nursingchartvalue AS DOUBLE) BETWEEN 3 AND 15
    AND n.nursingchartoffset BETWEEN 0 AND a.unitdischargeoffset
  GROUP BY 1,2
), mh AS (
  SELECT v.patientunitstayid, CAST(FLOOR(v.observationoffset / 60.0) AS BIGINT) hr,
         MIN(v.systemicmean) AS map_min
  FROM eicu.vitalPeriodic v JOIN sepsis_basic_eicu b USING (patientunitstayid)
  JOIN adult a USING (patientunitstayid)
  WHERE v.systemicmean BETWEEN 20 AND 250
    AND v.observationoffset BETWEEN 0 AND a.unitdischargeoffset GROUP BY 1,2
), uh AS (
  SELECT u.patientunitstayid, CAST(FLOOR(u.intakeoutputoffset / 60.0) AS BIGINT) hr,
         SUM(u.cellvaluenumeric) AS urine_ml
  FROM eicu.intakeOutput u JOIN sepsis_basic_eicu b USING (patientunitstayid)
  JOIN adult a USING (patientunitstayid)
  WHERE (lower(trim(u.celllabel)) IN
           ('urine','urine catheter','urine, void:','urine output (ml)-urethral catheter')
         OR regexp_matches(lower(trim(u.celllabel)),
              '^(urinary catheter output:|output \(ml\)-.*urinary catheter|output amt-urinary catheter|sn urine output\(ml\)|urine output-|suprapubic urine output)'))
    AND u.cellvaluenumeric BETWEEN 0 AND 3000
    AND u.intakeoutputoffset BETWEEN 0 AND a.unitdischargeoffset
  GROUP BY 1,2
), vh AS (
  SELECT patientunitstayid, CAST(FLOOR(infusionoffset / 60.0) AS BIGINT) hr,
         MAX(CASE WHEN drug = 'norepinephrine' THEN dose_mcgkgmin END) ne,
         MAX(CASE WHEN drug = 'epinephrine' THEN dose_mcgkgmin END) epi,
         MAX(CASE WHEN drug = 'dopamine' THEN dose_mcgkgmin END) dopa,
         MAX(CASE WHEN drug = 'dobutamine' THEN 1 ELSE 0 END) dobutamine,
         MAX(CASE WHEN drug IN ('norepinephrine','epinephrine') AND dose_unknown=1 THEN 1 ELSE 0 END) ne_epi_unknown,
         MAX(CASE WHEN drug = 'dopamine' AND dose_unknown=1 THEN 1 ELSE 0 END) dopa_unknown
  FROM pressor p JOIN adult a USING (patientunitstayid)
  WHERE p.infusionoffset BETWEEN 0 AND a.unitdischargeoffset
  GROUP BY 1,2
)
SELECT g.patientunitstayid, g.hr, g.score_min,
       lh.platelet, lh.bilirubin, lh.creatinine, rh.resp_score, gh.gcs,
       mh.map_min, uh.urine_ml, vh.ne, vh.epi, vh.dopa, vh.dobutamine,
       vh.ne_epi_unknown, vh.dopa_unknown
FROM score_grid g
LEFT JOIN lh USING (patientunitstayid, hr)
LEFT JOIN rh USING (patientunitstayid, hr)
LEFT JOIN gh USING (patientunitstayid, hr)
LEFT JOIN mh USING (patientunitstayid, hr)
LEFT JOIN uh USING (patientunitstayid, hr)
LEFT JOIN vh USING (patientunitstayid, hr);

CREATE TEMP TABLE sofa_hourly AS
WITH rolling AS (
  SELECT *,
    MAX(resp_score) OVER w AS r_resp,
    MIN(platelet) OVER w AS r_platelet,
    MAX(bilirubin) OVER w AS r_bilirubin,
    MIN(gcs) OVER w AS r_gcs,
    MIN(map_min) OVER w AS r_map,
    MAX(ne) OVER w AS r_ne,
    MAX(epi) OVER w AS r_epi,
    MAX(dopa) OVER w AS r_dopa,
    MAX(dobutamine) OVER w AS r_dobutamine,
    MAX(ne_epi_unknown) OVER w AS r_ne_epi_unknown,
    MAX(dopa_unknown) OVER w AS r_dopa_unknown,
    MAX(creatinine) OVER w AS r_creatinine,
    SUM(urine_ml) OVER w AS r_urine_ml,
    COUNT(urine_ml) OVER w AS r_urine_hours,
    MAX(CASE WHEN urine_ml IS NOT NULL THEN hr END) OVER w AS r_urine_last_h,
    MIN(CASE WHEN urine_ml IS NOT NULL THEN hr END) OVER w AS r_urine_first_h
  FROM hour_evidence
  WINDOW w AS (PARTITION BY patientunitstayid ORDER BY hr ROWS BETWEEN 23 PRECEDING AND CURRENT ROW)
), components AS (
  SELECT *,
    r_resp AS sofa_resp,
    CASE WHEN r_platelet < 20 THEN 4 WHEN r_platelet < 50 THEN 3
         WHEN r_platelet < 100 THEN 2 WHEN r_platelet < 150 THEN 1
         WHEN r_platelet IS NOT NULL THEN 0 END AS sofa_coag,
    CASE WHEN r_bilirubin >= 12 THEN 4 WHEN r_bilirubin >= 6 THEN 3
         WHEN r_bilirubin >= 2 THEN 2 WHEN r_bilirubin >= 1.2 THEN 1
         WHEN r_bilirubin IS NOT NULL THEN 0 END AS sofa_liver,
    CASE WHEN r_dopa > 15 OR r_epi > 0.1 OR r_ne > 0.1 THEN 4
         WHEN r_dopa > 5 OR r_epi > 0 OR r_ne > 0 OR r_ne_epi_unknown = 1 THEN 3
         WHEN r_dopa > 0 OR r_dobutamine = 1 OR r_dopa_unknown = 1 THEN 2
         WHEN r_map < 70 THEN 1
         WHEN r_map IS NOT NULL THEN 0 END AS sofa_cv,
    CASE WHEN r_gcs < 6 THEN 4 WHEN r_gcs < 10 THEN 3
         WHEN r_gcs < 13 THEN 2 WHEN r_gcs < 15 THEN 1
         WHEN r_gcs IS NOT NULL THEN 0 END AS sofa_cns,
    CASE WHEN r_creatinine >= 5 OR (r_urine_hours >= 12 AND r_urine_last_h-r_urine_first_h >= 18 AND r_urine_ml < 200) THEN 4
         WHEN r_creatinine >= 3.5 OR (r_urine_hours >= 12 AND r_urine_last_h-r_urine_first_h >= 18 AND r_urine_ml < 500) THEN 3
         WHEN r_creatinine >= 2 THEN 2 WHEN r_creatinine >= 1.2 THEN 1
         WHEN r_creatinine IS NOT NULL THEN 0 END AS sofa_renal
  FROM rolling
)
SELECT patientunitstayid, hr, score_min,
       sofa_resp, sofa_coag, sofa_liver, sofa_cv, sofa_cns, sofa_renal,
       COALESCE(sofa_resp,0)+COALESCE(sofa_coag,0)+COALESCE(sofa_liver,0)+
       COALESCE(sofa_cv,0)+COALESCE(sofa_cns,0)+COALESCE(sofa_renal,0) AS sofa_24hours,
       (sofa_resp IS NOT NULL)::INT+(sofa_coag IS NOT NULL)::INT+
       (sofa_liver IS NOT NULL)::INT+(sofa_cv IS NOT NULL)::INT+
       (sofa_cns IS NOT NULL)::INT+(sofa_renal IS NOT NULL)::INT AS observed_components,
       CASE WHEN r_ne_epi_unknown=1 OR r_dopa_unknown=1 THEN 1 ELSE 0 END AS unknown_pressor_dose_24h,
       r_urine_hours AS urine_recorded_hours_24h,
       r_urine_last_h-r_urine_first_h AS urine_span_hours_24h,
       r_urine_ml AS urine_total_ml_24h,
       CASE WHEN r_urine_hours >= 12 AND r_urine_last_h-r_urine_first_h >= 18 THEN 1 ELSE 0 END AS urine_24h_coverage
FROM components;

-- Two paths only. Baseline SOFA is assumed zero, so rise >=2 means score >=2.
-- Multiple anchors per stay are retained; each path takes its earliest eligible
-- SOFA end-time. No free-text organ-failure shortcut from the source code.
CREATE TEMP TABLE sepsis_path AS
SELECT i.patientunitstayid, i.path, MIN(s.score_min) AS path_t0_min
FROM infection_anchor i JOIN sofa_hourly s USING (patientunitstayid)
WHERE s.sofa_24hours >= 2
  AND s.score_min BETWEEN i.anchor_min - 2880 AND i.anchor_min + 1440
GROUP BY i.patientunitstayid, i.path;

CREATE TEMP TABLE sepsis AS
SELECT b.patientunitstayid, a.patienthealthsystemstayid, a.age_years,
       MIN(p.path_t0_min) AS sepsis_t0_min,
       MIN(p.path_t0_min) FILTER (WHERE p.path='abx_culture') AS abx_culture_t0_min,
       MIN(p.path_t0_min) FILTER (WHERE p.path='diagnosis') AS diagnosis_t0_min,
       (MIN(p.path_t0_min) IS NOT NULL)::INT AS sepsis3
FROM sepsis_basic_eicu b JOIN adult a USING (patientunitstayid)
LEFT JOIN sepsis_path p USING (patientunitstayid)
GROUP BY b.patientunitstayid, a.patienthealthsystemstayid, a.age_years;

CREATE TEMP TABLE shock AS
WITH v AS (
  SELECT s.patientunitstayid, MIN(p.infusionoffset) first_vaso_min,
         MAX(p.dose_unknown) unknown_dose_in_window
  FROM sepsis s JOIN pressor p USING (patientunitstayid)
  WHERE s.sepsis_t0_min IS NOT NULL
    AND p.drug IN ('norepinephrine','epinephrine','dopamine','vasopressin')
    AND p.infusionoffset BETWEEN s.sepsis_t0_min-1440 AND s.sepsis_t0_min+1440
  GROUP BY s.patientunitstayid
), l AS (
  SELECT s.patientunitstayid, MIN(x.labresultoffset) first_lactate_gt2_min
  FROM sepsis s JOIN eicu.lab x USING (patientunitstayid)
  WHERE s.sepsis_t0_min IS NOT NULL AND lower(x.labname)='lactate'
    AND x.labresult > 2
    AND x.labresultoffset BETWEEN s.sepsis_t0_min-1440 AND s.sepsis_t0_min+1440
  GROUP BY s.patientunitstayid
)
SELECT s.patientunitstayid, v.first_vaso_min, l.first_lactate_gt2_min,
       v.unknown_dose_in_window,
       (v.first_vaso_min IS NOT NULL AND l.first_lactate_gt2_min IS NOT NULL)::INT AS septic_shock,
       CASE WHEN v.first_vaso_min IS NOT NULL AND l.first_lactate_gt2_min IS NOT NULL
            THEN GREATEST(s.sepsis_t0_min,v.first_vaso_min,l.first_lactate_gt2_min) END AS septic_shock_t0_min
FROM sepsis s LEFT JOIN v USING (patientunitstayid)
LEFT JOIN l USING (patientunitstayid);

CREATE TEMP TABLE eicu_sepsis_shock_v2_iv AS
SELECT s.*, sh.septic_shock, sh.septic_shock_t0_min,
       sh.first_vaso_min, sh.first_lactate_gt2_min,
       sh.unknown_dose_in_window,
       q.sofa_24hours AS sofa_at_sepsis_t0, q.observed_components,
       q.sofa_resp, q.sofa_coag, q.sofa_liver, q.sofa_cv, q.sofa_cns, q.sofa_renal,
       q.unknown_pressor_dose_24h, q.urine_24h_coverage,
       q.urine_recorded_hours_24h, q.urine_span_hours_24h, q.urine_total_ml_24h
FROM sepsis s JOIN shock sh USING (patientunitstayid)
LEFT JOIN sofa_hourly q ON q.patientunitstayid=s.patientunitstayid
                       AND q.score_min=s.sepsis_t0_min;

COPY (SELECT * FROM eicu_sepsis_shock_v2_iv ORDER BY patientunitstayid)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_shock_v2_iv.csv' (HEADER, DELIMITER ',');
COPY (SELECT * FROM sepsis_path ORDER BY patientunitstayid,path)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_paths_v2_iv.csv' (HEADER, DELIMITER ',');
COPY (SELECT COALESCE(routeadmin, '<NULL>') AS routeadmin,
             regexp_matches(lower(trim(COALESCE(routeadmin, ''))),
               '^(iv(p(b)?)?([ /()._-]|$)|intraven|(periph|central|cosig) iv([ /()._-]|$))')
               AS accepted_for_abx_culture,
             COUNT(*) AS n_orders,
             COUNT(DISTINCT patientunitstayid) AS n_stays
      FROM antibiotic GROUP BY 1,2 ORDER BY n_orders DESC)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_antibiotic_route_audit_v2_iv.csv' (HEADER, DELIMITER ',');
COPY (SELECT drug,drugname_lc,matched_medication_name,dose_source,weight_imputed_80kg,
             COUNT(*) n_records, COUNT(DISTINCT patientunitstayid) n_stays
      FROM pressor GROUP BY 1,2,3,4,5 ORDER BY n_records DESC)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_pressor_dose_audit_v2_iv.csv' (HEADER, DELIMITER ',');
COPY (SELECT COUNT(*) AS candidate_stays,
             COUNT(*) FILTER (WHERE sepsis3=1) AS sepsis_stays,
             COUNT(*) FILTER (WHERE septic_shock=1) AS shock_stays,
             COUNT(*) FILTER (WHERE abx_culture_t0_min IS NOT NULL) AS abx_culture_path,
             COUNT(*) FILTER (WHERE diagnosis_t0_min IS NOT NULL) AS diagnosis_path,
             COUNT(*) FILTER (WHERE abx_culture_t0_min IS NOT NULL AND diagnosis_t0_min IS NOT NULL) AS both_paths,
             COUNT(*) FILTER (WHERE septic_shock=1 AND unknown_dose_in_window=1) AS shock_unknown_dose
      FROM eicu_sepsis_shock_v2_iv)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_shock_audit_v2_iv.csv' (HEADER, DELIMITER ',');
