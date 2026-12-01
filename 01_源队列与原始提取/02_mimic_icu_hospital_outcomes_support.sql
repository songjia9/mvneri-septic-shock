-- ============================================================================
-- SQL-04b: outcomes & treatment intensity (DuckDB)
-- 配套: 研究方案 v1.0 §8 (结局, landmark 后起算) + §9 (治疗强度仅用于表型刻画)
--
-- 输入 : 数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv (stay_id, tv)
-- 输出 : 数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv
--        列: stay_id, vent_24h, steroid_24h, crrt_24h,
--            icu_death, hosp_death, dod, icu_outtime, landmark_in_icu,
--            lactate_72h, vaso_days_28d
--
-- 运行 (从 /path/to/VNERi):
--   duckdb -readonly /path/to/physionet-data/MIMIC_IV_3.1/mimic4.db \
--     -f 数据和代码/tv_extraction_mimiciv_v1.0_results/sql04b_outcomes_duckdb_v1.0.sql
--
-- 口径说明 (2026-10-11 修订版, 依据用户本地审计结论):
--  1) 治疗强度 (通气/激素/CRRT): [tv, tv+24h] 内有记录即记 1, 仅用于表型刻画,
--     不进入调整集 (方案 §9)。
--     通气: mimiciv_derived.ventilation 起止与窗重叠, 且 ventilation_status 为
--       机械通气 ('InvasiveVent','NonInvasiveVent','Tracheostomy'); 仅氧疗
--       (SupplementalOxygen)、HFNC、None 不计 (用户审计: 原定义 7,881 阳性中
--       1,021 个仅为氧疗/HFNC)。
--     激素: mimiciv_hosp.prescriptions 药名匹配 (氢化可的松/甲强龙/地塞米松/
--       泼尼松类), 处方起止与窗重叠, 且 route 为 IV (ILIKE '%IV%');
--       眼/耳/外用/直肠/途径不明不计 (用户审计: 原 1,485 阳性中 57 个仅为此类)。
--       注意 inputevents 无激素输注记录, 不用它。
--     CRRT: mimiciv_icu.procedureevents 指定 itemid
--       (225802, 225803, 225809, 225955; 用户 Q0 核对为 CRRT/CVVHD/CVVHDF/SCUF),
--       起止与窗重叠。inputevents 中命中的 CRRT 标签均为添加药物, 不用它。
--  2) ICU 死亡: 优先用 admissions.deathtime (精确时刻)；仅当院内死亡且
--     deathtime 缺失时，以 admissions.dischtime 回退。判定时刻落在
--     [icu_intime, icu_outtime] 内记 1。patients.dod 只有 DATE 精度，
--     仅保留作描述。此队列 3 例院内死亡缺失 deathtime，均有窗内 dischtime。
--     院内死亡: hospital_expire_flag。
--  3) landmark = tv+24h; landmark_in_icu = landmark 时刻存活 (同一死亡时刻口径)
--     且仍在 ICU (outtime > landmark; outtime 缺失视为仍在 ICU)。
--     原 dod 口径至少 222 例被误排除, 已修正。
--     landmark 后的结局 (ICU 死亡/住院日等) 由 Python 按 deathtime/outtime 推导。
--  4) 72h 乳酸: [tv+66h, tv+78h] 内最接近 tv+72h 者 (乳酸清除率用)。
--  5) vaso_days_28d: [tv, tv+28d) 内有任一升压药输注覆盖的天数 (7 种药, 同 tv 口径);
--     28 天无升压药天数 = 28 - vaso_days_28d, 死亡者计 0 (Python 推导)。
-- ============================================================================

-- Q0 预检 (2026-10-11 修订版; 先单独运行):
-- (a) 通气表 (已核对: stay_id, starttime, endtime, ventilation_status):
-- SELECT column_name FROM (DESCRIBE mimiciv_derived.ventilation);
-- (b) CRRT procedureevents 条目核对 (期望 4 个 itemid 均为 CRRT 相关):
-- SELECT itemid, label, COUNT(*) AS n
-- FROM mimiciv_icu.d_items
-- WHERE itemid IN (225802, 225803, 225809, 225955)
-- GROUP BY itemid, label;
-- (c) 激素处方药名预览:
-- SELECT drug, COUNT(*) AS n
-- FROM mimiciv_hosp.prescriptions
-- WHERE drug ILIKE '%hydrocortisone%' OR drug ILIKE '%methylprednisolone%'
--    OR drug ILIKE '%dexamethasone%' OR drug ILIKE '%prednisone%'
--    OR drug ILIKE '%prednisolone%'
-- GROUP BY drug ORDER BY n DESC LIMIT 20;
-- (d) 通气状态值核对 (本库含 InvasiveVent/NonInvasiveVent/Tracheostomy; 仅氧疗/HFNC/None 不计):
-- SELECT ventilation_status, COUNT(*) AS n
-- FROM mimiciv_derived.ventilation
-- GROUP BY ventilation_status ORDER BY n DESC;
-- (e) 激素处方途径核对 (期望 IV 类为主; 眼/耳/外用/直肠/NULL 不计):
-- SELECT route, COUNT(*) AS n
-- FROM mimiciv_hosp.prescriptions
-- WHERE drug ILIKE '%hydrocortisone%' OR drug ILIKE '%methylprednisolone%'
--    OR drug ILIKE '%dexamethasone%' OR drug ILIKE '%prednisone%'
--    OR drug ILIKE '%prednisolone%'
-- GROUP BY route ORDER BY n DESC;

CREATE TEMP TABLE cohort AS
SELECT c.stay_id, c.subject_id, c.hadm_id,
       CAST(c.tv AS TIMESTAMP) AS tv
FROM read_csv('数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv',
              header = true) AS c;

-- 治疗强度 [tv, tv+24h] (2026-10-11 修订: 激素改 prescriptions, CRRT 改 procedureevents)
CREATE TEMP TABLE st_stays AS
SELECT DISTINCT c.stay_id
FROM cohort AS c
JOIN mimiciv_hosp.prescriptions AS rx ON rx.hadm_id = c.hadm_id
WHERE (rx.drug ILIKE '%hydrocortisone%' OR rx.drug ILIKE '%methylprednisolone%'
    OR rx.drug ILIKE '%dexamethasone%' OR rx.drug ILIKE '%prednisone%'
    OR rx.drug ILIKE '%prednisolone%')
  AND rx.route ILIKE '%IV%'  -- 全身用药限定 IV; 眼/耳/外用/直肠/途径不明不计
  AND rx.starttime < c.tv + INTERVAL '24 hours'
  AND (rx.stoptime IS NULL OR rx.stoptime > c.tv);

CREATE TEMP TABLE cr_stays AS
SELECT DISTINCT c.stay_id
FROM cohort AS c
JOIN mimiciv_icu.procedureevents AS pe ON pe.stay_id = c.stay_id
WHERE pe.itemid IN (225802, 225803, 225809, 225955)  -- CRRT/CVVHD/CVVHDF/SCUF (用户 Q0 核对)
  AND pe.starttime < c.tv + INTERVAL '24 hours'
  AND (pe.endtime IS NULL OR pe.endtime > c.tv);

CREATE TEMP TABLE tx AS
SELECT c.stay_id,
       MAX(CASE WHEN v.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS vent_24h,
       MAX(CASE WHEN s.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS steroid_24h,
       MAX(CASE WHEN r.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS crrt_24h
FROM cohort AS c
LEFT JOIN mimiciv_derived.ventilation AS v
  ON v.stay_id = c.stay_id
 AND v.ventilation_status IN ('InvasiveVent', 'NonInvasiveVent', 'Tracheostomy')
 AND v.starttime < c.tv + INTERVAL '24 hours'
 AND v.endtime > c.tv
LEFT JOIN st_stays AS s ON s.stay_id = c.stay_id
LEFT JOIN cr_stays AS r ON r.stay_id = c.stay_id
GROUP BY c.stay_id;

-- 结局 (院内死亡缺失 deathtime 时回退到 dischtime; dod 仅保留作描述)
CREATE TEMP TABLE oc AS
SELECT c.stay_id,
       CASE WHEN COALESCE(a.deathtime,
                          CASE WHEN a.hospital_expire_flag = 1 THEN a.dischtime END)
                   BETWEEN i.intime AND i.outtime THEN 1 ELSE 0 END
         AS icu_death,
       a.hospital_expire_flag AS hosp_death,
       p.dod,
       i.outtime AS icu_outtime,
       CASE WHEN (COALESCE(a.deathtime,
                           CASE WHEN a.hospital_expire_flag = 1 THEN a.dischtime END)
                    IS NULL
                    OR COALESCE(a.deathtime,
                                CASE WHEN a.hospital_expire_flag = 1 THEN a.dischtime END)
                       > c.tv + INTERVAL '24 hours')
             AND (i.outtime IS NULL OR i.outtime > c.tv + INTERVAL '24 hours')
            THEN 1 ELSE 0 END AS landmark_in_icu
FROM cohort AS c
JOIN mimiciv_icu.icustays AS i ON i.stay_id = c.stay_id
JOIN mimiciv_hosp.patients AS p ON p.subject_id = c.subject_id
JOIN mimiciv_hosp.admissions AS a ON a.hadm_id = c.hadm_id;

-- 72h 乳酸
CREATE TEMP TABLE lac72 AS
SELECT stay_id, lactate AS lactate_72h
FROM (
    SELECT c.stay_id, bg.lactate,
           ROW_NUMBER() OVER (
             PARTITION BY c.stay_id
             ORDER BY ABS(EXTRACT(EPOCH FROM (bg.charttime - (c.tv + INTERVAL '72 hours'))))
           ) AS rn
    FROM cohort AS c
    JOIN mimiciv_derived.bg AS bg ON bg.hadm_id = c.hadm_id
    WHERE bg.charttime BETWEEN c.tv + INTERVAL '66 hours' AND c.tv + INTERVAL '78 hours'
      AND bg.lactate IS NOT NULL
) WHERE rn = 1;

-- 28 天升压药覆盖天数 (7 种药, 同 tv 口径的药物映射)
CREATE TEMP TABLE drug_map AS
SELECT d.itemid,
       CASE
         WHEN d.label ILIKE '%norepinephrine%' THEN 'NE'
         WHEN d.label ILIKE '%phenylephrine%' THEN 'PHE'
         WHEN d.label ILIKE '%epinephrine%' THEN 'EPI'
         WHEN d.label ILIKE '%dopamine%' THEN 'DOP'
         WHEN d.label ILIKE '%vasopressin%' THEN 'VASO'
         WHEN d.label ILIKE '%metaraminol%' THEN 'MET'
         WHEN d.label ILIKE '%angiotensin%' THEN 'ANG2'
       END AS drug_group
FROM mimiciv_icu.d_items AS d
WHERE d.linksto = 'inputevents'
  AND (d.label ILIKE '%norepinephrine%' OR d.label ILIKE '%epinephrine%'
    OR d.label ILIKE '%phenylephrine%' OR d.label ILIKE '%dopamine%'
    OR d.label ILIKE '%vasopressin%' OR d.label ILIKE '%metaraminol%'
    OR d.label ILIKE '%angiotensin%');

CREATE TEMP TABLE days AS
SELECT c.stay_id, c.tv, r.d AS day
FROM cohort AS c
CROSS JOIN (SELECT * FROM range(0, 28) AS t(d)) AS r;

CREATE TEMP TABLE vaso_days AS
SELECT dy.stay_id, COUNT(DISTINCT dy.day) AS vaso_days_28d
FROM days AS dy
WHERE EXISTS (
    SELECT 1
    FROM mimiciv_icu.inputevents AS ie
    JOIN drug_map AS dm ON dm.itemid = ie.itemid
    WHERE ie.stay_id = dy.stay_id
      AND ie.starttime IS NOT NULL AND ie.rate IS NOT NULL AND ie.rate > 0
      AND ie.starttime < dy.tv + (dy.day + 1) * INTERVAL '1 day'
      AND (ie.endtime IS NULL OR ie.endtime > dy.tv + dy.day * INTERVAL '1 day')
)
GROUP BY dy.stay_id;

COPY (
    SELECT c.stay_id,
           COALESCE(t.vent_24h, 0) AS vent_24h,
           COALESCE(t.steroid_24h, 0) AS steroid_24h,
           COALESCE(t.crrt_24h, 0) AS crrt_24h,
           o.icu_death, o.hosp_death, o.dod, o.icu_outtime, o.landmark_in_icu,
           l.lactate_72h,
           COALESCE(vd.vaso_days_28d, 0) AS vaso_days_28d
    FROM cohort AS c
    LEFT JOIN tx AS t ON t.stay_id = c.stay_id
    LEFT JOIN oc AS o ON o.stay_id = c.stay_id
    LEFT JOIN lac72 AS l ON l.stay_id = c.stay_id
    LEFT JOIN vaso_days AS vd ON vd.stay_id = c.stay_id
    ORDER BY c.stay_id
)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv'
(HEADER, DELIMITER ',');

-- 提取后审计 (单独运行, 结果贴回对话):
-- SELECT COUNT(*) AS n,
--        SUM(icu_death) AS n_icu_death, SUM(hosp_death) AS n_hosp_death,
--        SUM(landmark_in_icu) AS n_landmark,
--        SUM(vent_24h) AS n_vent, SUM(steroid_24h) AS n_steroid, SUM(crrt_24h) AS n_crrt,
--        COUNT(*) FILTER (WHERE lactate_72h IS NOT NULL) AS n_lac72
-- FROM read_csv('数据和代码/tv_extraction_mimiciv_v1.0_results/outcomes.csv', header = true);
