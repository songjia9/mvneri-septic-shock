-- =====================================================================
-- Q1_eicu: tv(轨迹时间零点)提取审计 (DuckDB, eicu.db)
-- 版本: v1.0 | 2026-10-12
-- 口径: tv = 5 种休克用药(NE/EPI/DOP/PHE/VASO)中最早实际输注时刻
--       (MET/ANG2 本库 Q0 实测无人使用;DOB 是正性肌力药,不在 NEE 公式内,不计入 tv)
--       主分析要求 tv ∈ t0±1440 分钟 (t0 = sepsis_t0,分钟精度)
-- 说明: 只读查询;先填 CONFIG 再运行
-- =====================================================================

-- ============ CONFIG(运行前填) ============
-- 把 <休克队列表名> 换成 v2_iv 在本地 eicu.db 建的表名,t0 字段换成实际字段名
-- (草案终表 SELECT 里是 sepsis_t0_min;若字段名不同请改)
CREATE OR REPLACE TEMP VIEW shock AS
SELECT patientunitstayid, sepsis_t0_min AS t0_min
FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_shock_v2_iv.csv')
WHERE septic_shock = 1;
-- =========================================

-- 药物分类器(与 Q0 C0 一致;NE 优先,避免 EPI 交叉)
-- 用法: 后续查询引用 tv_base

-- Q1a: 每 stay 的 tv (最早输注时刻与药物)
-- 看什么: tv_drug 分布、tv 缺失 stay 数
WITH drugrec AS (
  SELECT i.patientunitstayid, i.infusionoffset,
         CASE WHEN lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' THEN 'NE'
              WHEN lower(i.drugname) LIKE '%epinephrine%' THEN 'EPI'
              WHEN lower(i.drugname) LIKE '%dopamine%' THEN 'DOP'
              WHEN lower(i.drugname) LIKE '%phenylephrine%' THEN 'PHE'
              WHEN lower(i.drugname) LIKE '%vasopressin%' THEN 'VASO' END AS drug_class
  FROM infusiondrug i
  WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%'
      OR lower(i.drugname) LIKE '%epinephrine%'
      OR lower(i.drugname) LIKE '%dopamine%'
      OR lower(i.drugname) LIKE '%phenylephrine%'
      OR lower(i.drugname) LIKE '%vasopressin%')
    AND TRY_CAST(i.drugrate AS DOUBLE) IS NOT NULL
    AND TRY_CAST(i.drugrate AS DOUBLE) > 0
    AND lower(i.drugrate) NOT LIKE '%off%'
),
tv AS (
  SELECT patientunitstayid, MIN(infusionoffset) AS tv_offset
  FROM drugrec GROUP BY 1
),
tvdrug AS (
  SELECT d.patientunitstayid, MIN(d.drug_class) AS tv_drug
  FROM drugrec d JOIN tv t
    ON d.patientunitstayid = t.patientunitstayid AND d.infusionoffset = t.tv_offset
  GROUP BY 1
)
SELECT s.patientunitstayid, s.t0_min, t.tv_offset, td.tv_drug,
       (t.tv_offset - s.t0_min) AS tv_minus_t0_min,
       CASE WHEN t.tv_offset BETWEEN s.t0_min - 1440 AND s.t0_min + 1440 THEN 1 ELSE 0 END AS in_main_window
FROM shock s
LEFT JOIN tv t ON s.patientunitstayid = t.patientunitstayid
LEFT JOIN tvdrug td ON s.patientunitstayid = td.patientunitstayid
ORDER BY s.patientunitstayid;
-- 注: 把上面结果存成 tv_eicu.csv 供 Q2/后续使用:
-- COPY (上面查询) TO 'tv_eicu.csv' (HEADER, DELIMITER ',');

-- Q1b: tv_drug 分布
-- 看什么: 各药作为最早用药的比例;对照 MIMIC (NE 3459/PHE 3331/EPI 1018/DOP 347/VASO 98)
-- (依赖 Q1a 的 CTE,单独运行时把 Q1a 的 WITH 部分复制过来)
-- Q1c: tv - t0 分布
-- 看什么: 中位数/P25/P75;决定: tv 是否贴着 t0 (MIMIC 中位数 -0.52h)
-- Q1d: 主分析窗覆盖率
-- 看什么: tv∈t0±24h 的 stay 比例; tv<t0-24h 的被排除数
-- Q1e: 无 tv 的休克 stay
-- 看什么: 这些 stay 在窗口内用的什么药(是否只有 DOB);决定:是否个案核查
WITH drugrec AS (
  SELECT i.patientunitstayid, i.infusionoffset, i.drugname,
         CASE WHEN lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%' THEN 'NE'
              WHEN lower(i.drugname) LIKE '%epinephrine%' THEN 'EPI'
              WHEN lower(i.drugname) LIKE '%dopamine%' THEN 'DOP'
              WHEN lower(i.drugname) LIKE '%dobutamine%' THEN 'DOB'
              WHEN lower(i.drugname) LIKE '%phenylephrine%' THEN 'PHE'
              WHEN lower(i.drugname) LIKE '%vasopressin%' THEN 'VASO' END AS drug_class
  FROM infusiondrug i
  WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%'
      OR lower(i.drugname) LIKE '%epinephrine%'
      OR lower(i.drugname) LIKE '%dopamine%' OR lower(i.drugname) LIKE '%dobutamine%'
      OR lower(i.drugname) LIKE '%phenylephrine%' OR lower(i.drugname) LIKE '%vasopressin%')
    AND TRY_CAST(i.drugrate AS DOUBLE) IS NOT NULL
    AND TRY_CAST(i.drugrate AS DOUBLE) > 0
    AND lower(i.drugrate) NOT LIKE '%off%'
)
SELECT s.patientunitstayid,
       (SELECT STRING_AGG(DISTINCT d.drug_class, ',' ORDER BY d.drug_class)
        FROM drugrec d WHERE d.patientunitstayid = s.patientunitstayid
          AND d.infusionoffset BETWEEN s.t0_min - 1440 AND s.t0_min + 1440) AS drugs_in_window
FROM shock s
WHERE NOT EXISTS (
  SELECT 1 FROM drugrec d
  WHERE d.patientunitstayid = s.patientunitstayid
    AND d.drug_class IN ('NE','EPI','DOP','PHE','VASO')
);

-- Q1f: tv 起 24 小时 DAP 小时覆盖率 (Q0 发现 systemicdiastolic 行级仅 19%)
-- 看什么: 24 个小时里有 DAP 的小时占比 (有创 vitalperiodic + 无创 vitalaperiodic)
-- 决定: DAP 缺失是否会把轨迹集砍掉一大块;是否需要在 SQL-02 加 nursecharting 补充
-- 注: 需要先有 tv; 若 Q1a 已存 tv_eicu.csv,把 shock 换成 read_csv('tv_eicu.csv')
WITH tv AS (
  SELECT patientunitstayid, tv_offset FROM (
    SELECT i.patientunitstayid, MIN(i.infusionoffset) AS tv_offset
    FROM infusiondrug i
    WHERE (lower(i.drugname) LIKE '%norepinephrine%' OR lower(i.drugname) LIKE '%noradrenalin%'
        OR lower(i.drugname) LIKE '%epinephrine%'
        OR lower(i.drugname) LIKE '%dopamine%'
        OR lower(i.drugname) LIKE '%phenylephrine%'
        OR lower(i.drugname) LIKE '%vasopressin%')
      AND TRY_CAST(i.drugrate AS DOUBLE) IS NOT NULL
      AND TRY_CAST(i.drugrate AS DOUBLE) > 0
      AND lower(i.drugrate) NOT LIKE '%off%'
    GROUP BY 1
  )
),
hours AS (
  SELECT t.patientunitstayid, t.tv_offset, h.hr
  FROM tv t CROSS JOIN (SELECT UNNEST(range(0,24)) AS hr) h
),
dap AS (
  SELECT patientunitstayid,
         CAST((observationoffset - tv_offset)/60 AS INTEGER) AS hr,
         MAX(1) AS has_dap
  FROM (SELECT v.patientunitstayid, v.observationoffset, v.systemicdiastolic AS dap, t.tv_offset
        FROM vitalperiodic v JOIN tv t ON v.patientunitstayid = t.patientunitstayid
        WHERE v.systemicdiastolic IS NOT NULL
        UNION ALL
        SELECT v.patientunitstayid, v.observationoffset, v.noninvasivediastolic, t.tv_offset
        FROM vitalaperiodic v JOIN tv t ON v.patientunitstayid = t.patientunitstayid
        WHERE v.noninvasivediastolic IS NOT NULL)
  WHERE observationoffset >= tv_offset AND observationoffset < tv_offset + 1440
  GROUP BY 1, 2
)
SELECT COUNT(*) AS n_stay_hours,
       SUM(CASE WHEN d.has_dap = 1 THEN 1 ELSE 0 END) AS n_hours_with_dap,
       ROUND(100.0*SUM(CASE WHEN d.has_dap = 1 THEN 1 ELSE 0 END)/COUNT(*),1) AS dap_hour_pct,
       COUNT(DISTINCT h.patientunitstayid) AS n_stays
FROM hours h LEFT JOIN dap d
  ON h.patientunitstayid = d.patientunitstayid AND h.hr = d.hr;
