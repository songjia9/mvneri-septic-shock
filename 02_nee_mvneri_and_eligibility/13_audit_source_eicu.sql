SET threads=3;
CREATE OR REPLACE TEMP VIEW tv AS SELECT * FROM read_csv_auto('数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/outcomes_index.csv');

-- use_default_bag: 0=主分析(未匹配 ml/hr 记 unknown); 1=敏感性(标准浓度默认)
CREATE OR REPLACE TEMP VIEW cfg AS SELECT 0 AS use_default_bag;
-- ===========================================

-- 体重
CREATE OR REPLACE TEMP VIEW wt AS
SELECT patientunitstayid,
       COALESCE(NULLIF(admissionweight, 0), NULLIF(dischargeweight, 0), 80) AS w
FROM patient;

-- 输注记录分类 (别名: levophed->NE, adrenalin->EPI; NE 优先避免交叉)
CREATE OR REPLACE TEMP VIEW prec AS
SELECT i.infusiondrugid, i.patientunitstayid, i.infusionoffset, i.drugname, i.drugrate, TRY_CAST(i.infusionrate AS DOUBLE) AS ml_rate,
       TRY_CAST(i.drugrate AS DOUBLE) AS rate_num,
       CASE WHEN lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' OR lower(i.drugname) LIKE '%levophed%' THEN 'NE'
            WHEN lower(i.drugname) LIKE '%epinephrine%' OR lower(i.drugname) LIKE '%adrenalin%' THEN 'EPI'
            WHEN lower(i.drugname) LIKE '%dopamine%' THEN 'DOP'
            WHEN lower(i.drugname) LIKE '%phenylephrine%' THEN 'PHE'
            WHEN lower(i.drugname) LIKE '%vasopressin%' THEN 'VASO' END AS drug_class,
       CASE
         WHEN i.drugname LIKE '%(mcg/kg/min)%' THEN 'mcg/kg/min'
         WHEN i.drugname LIKE '%(mcg/min)%' THEN 'mcg/min'
         WHEN i.drugname LIKE '%(mcg/kg/hr)%' OR i.drugname LIKE '%(mcg/kg/hour)%' THEN 'mcg/kg/hr'
         WHEN i.drugname LIKE '%(mcg/hr)%' THEN 'mcg/hr'
         WHEN i.drugname LIKE '%(mg/hr)%' THEN 'mg/hr'
         WHEN i.drugname LIKE '%(mg/min)%' THEN 'mg/min'
         WHEN i.drugname LIKE '%(mg/kg/min)%' THEN 'mg/kg/min'
         WHEN lower(i.drugname) LIKE '%(ml/hr)%' OR lower(i.drugname) LIKE '%(ml/h)%' THEN 'ml/hr'
         WHEN lower(i.drugname) LIKE '%(units/min)%' OR lower(i.drugname) LIKE '%(u/min)%' THEN 'units/min'
         WHEN lower(i.drugname) LIKE '%(units/hr)%' OR lower(i.drugname) LIKE '%(u/hr)%' OR lower(i.drugname) LIKE '%(units/hour)%' THEN 'units/hr'
         WHEN i.drugname LIKE '%()%' THEN 'missing_unit'
         ELSE 'other' END AS unit_pattern,
       CASE WHEN regexp_matches(lower(trim(i.drugrate)), '^(off|stopped|stop|discontinued)$') OR TRY_CAST(i.drugrate AS DOUBLE) = 0 THEN 1 ELSE 0 END AS is_stop
FROM infusiondrug i
JOIN tv t ON t.patientunitstayid = i.patientunitstayid
WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' OR lower(i.drugname) LIKE '%levophed%'
    OR lower(i.drugname) LIKE '%epinephrine%' OR lower(i.drugname) LIKE '%adrenalin%'
    OR lower(i.drugname) LIKE '%dopamine%'
    OR lower(i.drugname) LIKE '%phenylephrine%'
    OR lower(i.drugname) LIKE '%vasopressin%')
  AND i.infusionoffset >= t.tv_offset-120
  AND i.infusionoffset < least(t.unitdischargeoffset, t.tv_offset + 1560);

-- 配液袋匹配 (ml/hr 记录: 同 stay 同药、医嘱覆盖输注时刻、取最近医嘱的浓度)
CREATE OR REPLACE TEMP VIEW bagmatch AS
SELECT p.infusiondrugid,
       TRY_CAST(REGEXP_EXTRACT(lower(b.drugname), '([0-9]+(?:\.[0-9]+)?)\s*mg', 1) AS DOUBLE) AS bag_mg,
       TRY_CAST(REGEXP_EXTRACT(lower(b.drugname), '([0-9]+(?:\.[0-9]+)?)\s*units?', 1) AS DOUBLE) AS bag_units,
       TRY_CAST(REGEXP_EXTRACT(lower(b.drugname), '([0-9]+(?:\.[0-9]+)?)\s*ml', 1) AS DOUBLE) AS bag_ml
FROM (SELECT * FROM prec WHERE unit_pattern = 'ml/hr' AND rate_num IS NOT NULL AND rate_num > 0) p
LEFT JOIN LATERAL (
  SELECT m.drugname
  FROM medication m
  WHERE m.patientunitstayid = p.patientunitstayid
    AND m.drugordercancelled = false AND m.dosage IS NOT NULL
    AND CASE WHEN lower(m.drugname) LIKE '%norepinephrine%' OR lower(m.drugname) LIKE '%noradrenalin%' OR lower(m.drugname) LIKE '%levophed%' THEN 'NE'
             WHEN lower(m.drugname) LIKE '%epinephrine%' OR lower(m.drugname) LIKE '%adrenalin%' THEN 'EPI'
             WHEN lower(m.drugname) LIKE '%dopamine%' THEN 'DOP'
             WHEN lower(m.drugname) LIKE '%phenylephrine%' THEN 'PHE'
             WHEN lower(m.drugname) LIKE '%vasopressin%' THEN 'VASO' END = p.drug_class
    AND p.infusionoffset BETWEEN COALESCE(m.drugstartoffset, m.drugorderoffset)
        AND COALESCE(m.drugstopoffset, COALESCE(m.drugstartoffset, m.drugorderoffset) + 10080)
  ORDER BY COALESCE(m.drugstartoffset, m.drugorderoffset) DESC
  LIMIT 1
) b ON true;

-- 每记录标准化速率 + dose 状态
CREATE OR REPLACE TEMP VIEW prec_std AS
SELECT p.*,
       w.w,
       bm.bag_mg, bm.bag_units, bm.bag_ml,
       CASE
         WHEN p.is_stop = 1 THEN 0
         WHEN p.rate_num IS NULL OR p.rate_num <= 0 THEN NULL
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mcg/kg/min' THEN p.rate_num
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mcg/min' THEN p.rate_num / w.w
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mcg/kg/hr' THEN p.rate_num / 60
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mcg/hr' THEN p.rate_num / 60 / w.w
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mg/hr' THEN p.rate_num * 1000 / 60 / w.w
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mg/min' THEN p.rate_num * 1000 / w.w
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'mg/kg/min' THEN p.rate_num * 1000
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'ml/hr'
              AND bm.bag_mg IS NOT NULL AND bm.bag_ml >= 50
           THEN p.rate_num * bm.bag_mg * 1000 / bm.bag_ml / 60 / w.w
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'ml/hr'
              AND (SELECT use_default_bag FROM cfg) = 1
           THEN p.rate_num *
                CASE p.drug_class WHEN 'NE' THEN 0.016 WHEN 'EPI' THEN 0.016
                     WHEN 'DOP' THEN 1.6 WHEN 'PHE' THEN 0.1 END
                * 1000 / 60 / w.w
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'units/min' THEN p.rate_num
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'units/hr' THEN p.rate_num / 60
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'ml/hr'
              AND bm.bag_units IS NOT NULL AND bm.bag_ml >= 50
           THEN p.rate_num * bm.bag_units / bm.bag_ml / 60
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'ml/hr'
              AND (SELECT use_default_bag FROM cfg) = 1
           THEN p.rate_num * 0.2 / 60
         ELSE NULL END AS rate_std,
       CASE
         WHEN p.is_stop = 1 THEN 'stop'
         WHEN p.rate_num IS NULL THEN 'unknown_rate'
         WHEN p.rate_num <= 0 THEN 'nonpositive'
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern IN
              ('mcg/kg/min','mcg/min','mcg/kg/hr','mcg/hr','mg/hr','mg/min','mg/kg/min') THEN 'ok'
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'ml/hr'
              AND bm.bag_mg IS NOT NULL AND bm.bag_ml >= 50 THEN 'ok_bag'
         WHEN p.drug_class IN ('NE','EPI','DOP','PHE') AND p.unit_pattern = 'ml/hr'
              AND (SELECT use_default_bag FROM cfg) = 1 THEN 'ok_default_bag'
         WHEN p.drug_class = 'VASO' AND p.unit_pattern IN ('units/min','units/hr') THEN 'ok'
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'ml/hr'
              AND bm.bag_units IS NOT NULL AND bm.bag_ml >= 50 THEN 'ok_bag'
         WHEN p.drug_class = 'VASO' AND p.unit_pattern = 'ml/hr'
              AND (SELECT use_default_bag FROM cfg) = 1 THEN 'ok_default_bag'
         WHEN p.unit_pattern = 'missing_unit' THEN 'unknown_unit'
         WHEN p.unit_pattern = 'ml/hr' THEN 'unknown_mlhr'
         ELSE 'unknown_incompatible' END AS dose_status
FROM prec p
LEFT JOIN wt w ON w.patientunitstayid = p.patientunitstayid
LEFT JOIN bagmatch bm ON bm.infusiondrugid = p.infusiondrugid;


COPY (SELECT p.patientunitstayid, p.infusionoffset-t.tv_offset AS mn, p.drug_class,
 p.dose_status, p.rate_std, p.rate_num AS raw_rate, p.ml_rate,
 CASE WHEN p.rate_num>0 AND p.ml_rate=0 OR p.rate_num=0 AND p.ml_rate>0
 THEN true ELSE false END AS conflict
 FROM prec_std p JOIN tv t USING(patientunitstayid)
 WHERE p.drug_class IS NOT NULL)
 TO '修改_1/R1-M2_三库新版入选/private/eicu_doses.csv' (HEADER);
COPY (SELECT a.patientunitstayid, a.observationoffset-t.tv_offset AS mn,
 a.systemicdiastolic AS art,a.heartrate AS hr
 FROM vitalperiodic a JOIN tv t USING(patientunitstayid)
 WHERE a.observationoffset>=t.tv_offset AND a.observationoffset<least(t.unitdischargeoffset,t.tv_offset+1440)
 AND (a.systemicdiastolic IS NOT NULL OR a.heartrate IS NOT NULL))
 TO '修改_1/R1-M2_三库新版入选/private/eicu_vitals.csv' (HEADER);
COPY (SELECT a.patientunitstayid, a.observationoffset-t.tv_offset AS mn,
 a.noninvasivediastolic AS nip
 FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/vitalAperiodic.csv.gz') a JOIN tv t USING(patientunitstayid)
 WHERE a.observationoffset>=t.tv_offset AND a.observationoffset<least(t.unitdischargeoffset,t.tv_offset+1440)
 AND a.noninvasivediastolic IS NOT NULL)
 TO '修改_1/R1-M2_三库新版入选/private/eicu_nip.csv' (HEADER);

COPY (SELECT p.patientunitstayid,(x.cplitemoffset-p.tv_offset)*60 AS sec,lower(trim(x.cplitemvalue)) AS v
FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/carePlanGeneral.csv.gz') x
JOIN read_csv_auto('数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/outcomes_index.csv') p USING(patientunitstayid)
WHERE lower(x.cplgroup)='care limitation' AND x.cplitemvalue IS NOT NULL
AND x.cplitemoffset<least(p.tv_offset+1440,p.unitdischargeoffset))
TO '修改_1/R1-M2_三库新版入选/private/eicu_code.csv' (HEADER);
