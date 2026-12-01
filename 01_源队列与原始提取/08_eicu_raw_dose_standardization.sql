-- =====================================================================
-- Q2_eicu: 升压药剂量单位审计 (DuckDB, eicu.db)
-- 版本: v1.0 | 2026-10-12
-- 目标: 回答"休克窗口内每个 stay 有多少记录/小时能算出 NEE",分解 unknown 原因
-- 标准单位 (对齐 MIMIC 冻结口径 sql03):
--   NE/EPI/PHE/DOP -> mcg/kg/min; VASO -> units/min
-- 说明: 只读查询;先填 CONFIG 再运行
-- =====================================================================

-- ============ CONFIG(运行前填) ============
CREATE OR REPLACE TEMP VIEW shock AS
SELECT patientunitstayid, sepsis_t0_min AS t0_min
FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_shock_v2_iv.csv')
WHERE septic_shock = 1;
-- =========================================

-- 单位模式分类器 (与草案 dose_case 口径对齐,供 Q2a-Q2d 复用)
CREATE OR REPLACE TEMP VIEW prec AS
SELECT i.patientunitstayid, i.infusionoffset, i.drugname, i.drugrate,
       TRY_CAST(i.drugrate AS DOUBLE) AS rate_num,
       CASE WHEN lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' THEN 'NE'
            WHEN lower(i.drugname) LIKE '%epinephrine%' THEN 'EPI'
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
         WHEN lower(i.drugname) LIKE '%(units/hr)%' OR lower(i.drugname) LIKE '%(u/hr)%'
           OR lower(i.drugname) LIKE '%(units/hour)%' THEN 'units/hr'
         WHEN i.drugname LIKE '%()%' THEN 'missing_unit'
         WHEN lower(i.drugname) LIKE '%std%' OR lower(i.drugname) LIKE '%max%' THEN 'premix_bag'
         ELSE 'other' END AS unit_pattern
FROM infusiondrug i
WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%'
    OR lower(i.drugname) LIKE '%epinephrine%'
    OR lower(i.drugname) LIKE '%dopamine%'
    OR lower(i.drugname) LIKE '%phenylephrine%'
    OR lower(i.drugname) LIKE '%vasopressin%')
  AND lower(i.drugrate) NOT LIKE '%off%';

-- Q2a: 各药×单位模式的记录量与速率分布 (合理性核查)
-- 看什么: 每种单位的 p50/p99 是否在生理量级;对照 MIMIC (NE mcg/kg/min p50≈0.10)
-- 决定: 换算公式写进 SQL-03 前,先确认没有量级离谱的单位组
SELECT p.drug_class, p.unit_pattern,
       COUNT(*) AS n_records,
       COUNT(DISTINCT p.patientunitstayid) AS n_stays,
       ROUND(QUANTILE_CONT(p.rate_num, 0.5), 4) AS p50,
       ROUND(QUANTILE_CONT(p.rate_num, 0.99), 4) AS p99,
       ROUND(MAX(p.rate_num), 4) AS max_rate
FROM prec p
WHERE p.rate_num IS NOT NULL AND p.rate_num > 0
GROUP BY 1, 2 ORDER BY 1, 3 DESC;

-- Q2b: 休克窗口内 [t0-1440, t0+1440] 每 stay 的 unknown 分解
-- 看什么: stay 级 unknown 比例及原因构成;决定: NEE 可算比例,及补救优先级
WITH win AS (
  SELECT p.*, s.t0_min
  FROM prec p JOIN shock s ON p.patientunitstayid = s.patientunitstayid
  WHERE p.infusionoffset BETWEEN s.t0_min - 1440 AND s.t0_min + 1440
    AND p.rate_num IS NOT NULL AND p.rate_num > 0
),
flagged AS (
  SELECT *,
    CASE WHEN unit_pattern IN ('mcg/kg/min','mcg/min','mcg/kg/hr','mcg/hr','mg/hr','mg/min','mg/kg/min',
                               'units/min','units/hr','premix_bag') THEN 'computable'
         WHEN unit_pattern = 'missing_unit' THEN 'unknown_missing_unit'
         WHEN unit_pattern = 'ml/hr' THEN 'unknown_mlhr_needs_bag'
         ELSE 'unknown_other' END AS dose_status
  FROM win
)
SELECT COUNT(DISTINCT patientunitstayid) AS n_stays,
       SUM(CASE WHEN dose_status = 'computable' THEN 1 ELSE 0 END) AS n_computable_rec,
       SUM(CASE WHEN dose_status != 'computable' THEN 1 ELSE 0 END) AS n_unknown_rec,
       SUM(CASE WHEN dose_status = 'unknown_missing_unit' THEN 1 ELSE 0 END) AS n_missing_unit,
       SUM(CASE WHEN dose_status = 'unknown_mlhr_needs_bag' THEN 1 ELSE 0 END) AS n_mlhr,
       SUM(CASE WHEN dose_status = 'unknown_other' THEN 1 ELSE 0 END) AS n_other,
       COUNT(DISTINCT CASE WHEN dose_status != 'computable' THEN patientunitstayid END) AS n_stays_with_any_unknown
FROM flagged;

-- Q2c: (ml/hr) 记录的配液袋匹配率
-- 看什么: 多少 ml/hr 记录能在重叠医嘱中找到可提取的 mg/mL 浓度
-- 决定: 走"通用正则提取"(草案)还是"白名单+默认 4mg/250mL"(源库);匹配率低则必须用默认假设
WITH mlhr AS (
  SELECT p.patientunitstayid, p.infusionoffset, p.drug_class
  FROM prec p JOIN shock s ON p.patientunitstayid = s.patientunitstayid
  WHERE p.infusionoffset BETWEEN s.t0_min - 1440 AND s.t0_min + 1440
    AND p.unit_pattern = 'ml/hr' AND p.rate_num IS NOT NULL AND p.rate_num > 0
),
bag AS (
  SELECT m.patientunitstayid,
         COALESCE(m.drugstartoffset, m.drugorderoffset) AS start_o,
         m.drugstopoffset AS stop_o,
         (REGEXP_EXTRACT(lower(m.drugname), '([0-9]+(?:\.[0-9]+)?)\s*mg')) AS mg_s,
         (REGEXP_EXTRACT(lower(m.drugname), '([0-9]+(?:\.[0-9]+)?)\s*ml')) AS ml_s
  FROM medication m
  WHERE m.drugordercancelled = false AND m.dosage IS NOT NULL
)
SELECT COUNT(*) AS n_mlhr_rec,
       SUM(CASE WHEN EXISTS (
         SELECT 1 FROM bag b
         WHERE b.patientunitstayid = mlhr.patientunitstayid
           AND mlhr.infusionoffset BETWEEN b.start_o AND COALESCE(b.stop_o, b.start_o + 1440)
           AND b.mg_s IS NOT NULL AND b.ml_s IS NOT NULL
           AND TRY_CAST(b.ml_s AS DOUBLE) >= 50
       ) THEN 1 ELSE 0 END) AS n_matched_bag,
       ROUND(100.0*SUM(CASE WHEN EXISTS (
         SELECT 1 FROM bag b
         WHERE b.patientunitstayid = mlhr.patientunitstayid
           AND mlhr.infusionoffset BETWEEN b.start_o AND COALESCE(b.stop_o, b.start_o + 1440)
           AND b.mg_s IS NOT NULL AND b.ml_s IS NOT NULL
           AND TRY_CAST(b.ml_s AS DOUBLE) >= 50
       ) THEN 1 ELSE 0 END)/COUNT(*),1) AS match_pct
FROM mlhr;

-- Q2d: '()' 缺单位记录的 LOCF 可行性
-- 看什么: 有多少 () 记录的同 stay 同药存在带单位的记录(可前后借用)
-- 决定: 是否在 SQL-03 实现源库式 LOCF/FOCB 补救
WITH pu AS (
  SELECT p.patientunitstayid, p.drug_class, p.infusionoffset
  FROM prec p JOIN shock s ON p.patientunitstayid = s.patientunitstayid
  WHERE p.infusionoffset BETWEEN s.t0_min - 1440 AND s.t0_min + 1440
    AND p.unit_pattern = 'missing_unit' AND p.rate_num IS NOT NULL AND p.rate_num > 0
)
SELECT COUNT(*) AS n_paren_rec,
       SUM(CASE WHEN EXISTS (
         SELECT 1 FROM prec p2
         WHERE p2.patientunitstayid = pu.patientunitstayid
           AND p2.drug_class = pu.drug_class
           AND p2.unit_pattern NOT IN ('missing_unit','other')
       ) THEN 1 ELSE 0 END) AS n_rescuable_by_locf,
       COUNT(DISTINCT pu.patientunitstayid) AS n_stays_with_paren
FROM pu;

-- Q2e: 换算映射表(审计用: 每种单位模式 -> 标准单位的公式, 体重缺失回退 80kg)
-- NE/EPI/DOP/PHE -> mcg/kg/min:
--   (mcg/kg/min)×1; (mcg/min)÷wt; (mcg/kg/hr)÷60; (mcg/hr)÷60÷wt;
--   (mg/hr)×1000÷60÷wt; (mg/min)×1000÷wt; (mg/kg/min)×1000
-- VASO -> units/min: (units/min)×1; (units/hr)÷60; (ml/hr)按配液袋浓度换算
-- (ml/hr): 1000×rate×bag_mg/(bag_ml×60×wt) [NE/EPI/DOP/PHE] 或 rate×bag_units/bag_ml [VASO]
-- premix_bag (NE STD/MAX __ mg __ ml (mcg/min)): 视为 (mcg/min), 需体重
-- missing_unit: 经 Q2d 可补救的用 LOCF/FOCB,否则 unknown
SELECT 'mapping documented in comments' AS note;
