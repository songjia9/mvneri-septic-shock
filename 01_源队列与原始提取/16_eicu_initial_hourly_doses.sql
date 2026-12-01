-- =====================================================================
-- SQL-03_eicu: pressor_hourly (DuckDB, eicu.db)
-- 版本: v1.0 | 2026-10-12
-- 输入: tv_eicu.csv (5,163 行)
-- 输出:
--   1) pressor_hourly_eicu.csv — patientunitstayid, hr(0-23), ne, epi, dop, phe, vaso
--      (标准单位: 儿茶酚胺=mcg/kg/min, vaso=units/min), nee_computable, extreme_flag, 各药 dose_flag
--   2) unit_audit_eicu.csv — 剂量不可算记录明细
-- 口径:
--   1) 时点记录用 LOCF: 小时 h 速率 = tv+60(h+1) 时刻前最后一条记录的标准化速率;
--      无记录的小时记 0(视为真实零剂量); rate=0/'OFF' 为显式停药, 后续小时归 0 直到下一次正速率。
--   2) 剂量换算 (对齐 MIMIC sql03 标准单位):
--      NE/EPI/DOP/PHE -> mcg/kg/min: (mcg/kg/min)×1; (mcg/min)÷体重; (mcg/kg/hr)÷60;
--        (mcg/hr)÷60÷体重; (mg/hr)×1000÷60÷体重; (mg/min)×1000÷体重; (mg/kg/min)×1000;
--        (ml/hr) 有配液袋: rate×bag_mg×1000/bag_ml/60/体重
--      VASO -> units/min: (units/min)×1; (units/hr)÷60;
--        (ml/hr) 有配液袋: rate×bag_units/bag_ml
--      缺单位 ()、配液袋未匹配、无兼容单位的 -> dose unknown, 当小时 nee_computable=0。
--   3) ml/hr 未匹配配液袋: 主分析记 unknown; CONFIG use_default_bag=1 时用标准浓度默认
--      (NE/EPI 4mg/250mL, DOP 400mg/250mL, PHE 10mg/100mL, VASO 20units/100mL) 作敏感性。
--      注意: 默认浓度是假设, 结果中必须披露。
--   4) 合理性 flag (主分析保留, 仅标记; 敏感性再缩尾, 与 MIMIC 口径一致):
--      NE/EPI >5 mcg/kg/min, DOP >50, PHE >20, VASO >1 units/min 记 extreme=1。
--   5) 体重: admissionweight -> dischargeweight -> 80。
-- 运行: duckdb -readonly /path/to/physionet-data/eICU_2.0_database/eicu.db -f sql03_eicu_pressor_hourly_v1.sql
-- =====================================================================

-- ============ CONFIG(运行前核对) ============
CREATE OR REPLACE TEMP VIEW tv AS
SELECT patientunitstayid, t0_min, tv_offset, tv_drug
FROM read_csv('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv', header=true);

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
SELECT i.infusiondrugid, i.patientunitstayid, i.infusionoffset, i.drugname, i.drugrate,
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
       CASE WHEN lower(i.drugrate) LIKE '%off%' OR TRY_CAST(i.drugrate AS DOUBLE) = 0 THEN 1 ELSE 0 END AS is_stop
FROM infusiondrug i
JOIN tv t ON t.patientunitstayid = i.patientunitstayid
WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' OR lower(i.drugname) LIKE '%levophed%'
    OR lower(i.drugname) LIKE '%epinephrine%' OR lower(i.drugname) LIKE '%adrenalin%'
    OR lower(i.drugname) LIKE '%dopamine%'
    OR lower(i.drugname) LIKE '%phenylephrine%'
    OR lower(i.drugname) LIKE '%vasopressin%')
  AND i.infusionoffset >= t.tv_offset
  AND i.infusionoffset < t.tv_offset + 1440;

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

-- 小时 LOCF: 小时 h 取 tv+60(h+1) 前最后一条记录
COPY (
WITH hours AS (
  SELECT t.patientunitstayid, t.tv_offset, h.hr
  FROM tv t CROSS JOIN (SELECT UNNEST(range(0,24)) AS hr) h
),
ranked AS (
  SELECT h.patientunitstayid, h.hr, c.drug_class, c.rate_std, c.dose_status,
         ROW_NUMBER() OVER (PARTITION BY h.patientunitstayid, h.hr, c.drug_class
                            ORDER BY c.infusionoffset DESC, c.infusiondrugid DESC) AS rn
  FROM hours h
  JOIN prec_std c ON c.patientunitstayid = h.patientunitstayid
    AND c.infusionoffset >= h.tv_offset
    AND c.infusionoffset < h.tv_offset + (h.hr+1)*60
    AND c.dose_status != 'nonpositive'
),
lastrec AS (
  SELECT patientunitstayid, hr, drug_class, rate_std, dose_status
  FROM ranked WHERE rn = 1
),
wide AS (
  SELECT h.patientunitstayid, h.hr,
    MAX(CASE WHEN l.drug_class='NE' THEN l.rate_std END) AS ne,
    MAX(CASE WHEN l.drug_class='EPI' THEN l.rate_std END) AS epi,
    MAX(CASE WHEN l.drug_class='DOP' THEN l.rate_std END) AS dop,
    MAX(CASE WHEN l.drug_class='PHE' THEN l.rate_std END) AS phe,
    MAX(CASE WHEN l.drug_class='VASO' THEN l.rate_std END) AS vaso,
    MAX(CASE WHEN l.drug_class='NE' THEN l.dose_status END) AS ne_flag,
    MAX(CASE WHEN l.drug_class='EPI' THEN l.dose_status END) AS epi_flag,
    MAX(CASE WHEN l.drug_class='DOP' THEN l.dose_status END) AS dop_flag,
    MAX(CASE WHEN l.drug_class='PHE' THEN l.dose_status END) AS phe_flag,
    MAX(CASE WHEN l.drug_class='VASO' THEN l.dose_status END) AS vaso_flag
  FROM hours h LEFT JOIN lastrec l
    ON l.patientunitstayid = h.patientunitstayid AND l.hr = h.hr
  GROUP BY 1, 2
)
SELECT patientunitstayid, hr,
       COALESCE(ne, 0) AS ne, COALESCE(epi, 0) AS epi, COALESCE(dop, 0) AS dop,
       COALESCE(phe, 0) AS phe, COALESCE(vaso, 0) AS vaso,
       ne_flag, epi_flag, dop_flag, phe_flag, vaso_flag,
       CASE WHEN (ne  IS NULL OR epi IS NULL OR dop IS NULL OR phe IS NULL OR vaso IS NULL)
                 AND (ne_flag LIKE 'unknown%' OR epi_flag LIKE 'unknown%'
                   OR dop_flag LIKE 'unknown%' OR phe_flag LIKE 'unknown%' OR vaso_flag LIKE 'unknown%')
            THEN 0 ELSE 1 END AS nee_computable,
       CASE WHEN (COALESCE(ne,0) > 5) OR (COALESCE(epi,0) > 5) OR (COALESCE(dop,0) > 50)
                 OR (COALESCE(phe,0) > 20) OR (COALESCE(vaso,0) > 1) THEN 1 ELSE 0 END AS extreme_flag
FROM wide
ORDER BY patientunitstayid, hr
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/pressor_hourly_infusion.csv' (HEADER, DELIMITER ',');

-- unit_audit: 剂量不可算记录明细
COPY (
SELECT infusiondrugid, patientunitstayid, infusionoffset, drug_class, drugname, drugrate,
       unit_pattern, dose_status, bag_mg, bag_units, bag_ml
FROM prec_std
WHERE dose_status LIKE 'unknown%'
ORDER BY patientunitstayid, infusionoffset
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/unit_audit_infusion.csv' (HEADER, DELIMITER ',');
