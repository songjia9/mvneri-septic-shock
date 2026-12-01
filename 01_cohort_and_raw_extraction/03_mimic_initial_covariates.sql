-- ============================================================================
-- SQL-04a: baseline covariates (DuckDB) — 基线协变量, 测量窗 tv 前 24h 至 tv 后 1h
-- 配套: 研究方案 v1.0 §9 (协变量与调整集) + 修正案 v1.1
--
-- 输入 : 数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv (stay_id, tv, t0)
-- 输出 : 数据和代码/tv_extraction_mimiciv_v1.0_results/baseline.csv
--        列: stay_id, subject_id, hadm_id, age, gender,
--            sofa_resp, sofa_coag, sofa_liver, sofa_renal, sofa_cns, sofa_non_cv,
--            lactate_max_soi24, lactate_pre_tv,
--            charlson, infection_site, fluid_balance_ml
--
-- 运行 (从 /path/to/VNERi):
--   duckdb -readonly /path/to/physionet-data/MIMIC_IV_3.1/mimic4.db \
--     -f 数据和代码/tv_extraction_mimiciv_v1.0_results/sql04a_baseline_duckdb_v1.0.sql
--
-- 口径说明:
--  1) SOFA: 2026-10-31修正为已完成评价endtime位于[tv-24h,tv+1h]、距离tv最近；
--     等距时取较早者；非心血管SOFA为24h滚动呼吸+凝血+肝+肾+中枢之和(排除心血管构件,
--     因其与暴露的 MAP/剂量成分重叠, 方案 §9)。
--  2) 基线乳酸主定义: SOI ±24h 内最高乳酸 (mimiciv_derived.bg)。
--     敏感性定义 (tv 前 24h 内最接近 tv 者) 同表输出 lactate_pre_tv。
--  3) Charlson: mimiciv_derived.charlson (按 hadm_id)。
--  4) 感染部位: [t0-24h, t0+48h] 内最早的阳性培养标本类型映射
--     (肺/腹/泌尿/血流/其他/unknown); 映射规则见 infection_site CTE, 为近似口径。
--  5) tv 前液体平衡: [tv-24h, tv) 内入量 (inputevents 中标签匹配的晶体/胶体/血制品,
--     amount 单位 ml) 减去出量 (outputevents 全部, 单位 ml)。Q0 列出匹配到的
--     液体标签供核对; 近似口径, 方法中如实交代。
--  6) tv 时点初始 mVNERi (Model 3 用) 不在本 SQL 取, 由 Python 从 mvneri_hourly.csv 计算。
-- ============================================================================

-- Q0 预检 (先单独运行, 确认表结构/列名后再跑正式提取):
-- (a) sofa 表结构:
-- SELECT column_name, data_type FROM (DESCRIBE mimiciv_derived.sofa);
-- 期望列: stay_id, starttime, endtime, respiration, coagulation, liver,
--         cardiovascular, cns, renal (若列名不同请按实际修改下文)。
-- (b) bg 乳酸列:
-- SELECT column_name FROM (DESCRIBE mimiciv_derived.bg);
-- 期望有 charttime, hadm_id, lactate。
-- (c) charlson:
-- SELECT column_name FROM (DESCRIBE mimiciv_derived.charlson);
-- 期望有 hadm_id, charlson_comorbidity_index。
-- (d) 液体标签匹配预览 (2026-10-11 修订: 加 '%nacl%' 覆盖本库 225158=NaCl 0.9%):
-- SELECT d.label, COUNT(*) AS n
-- FROM mimiciv_icu.d_items d
-- WHERE d.linksto = 'inputevents'
--   AND (d.label ILIKE '%sodium chloride%' OR d.label ILIKE '%nacl%'
--     OR d.label ILIKE '%ringer%'
--     OR d.label ILIKE '%plasmalyte%' OR d.label ILIKE '%normosol%'
--     OR d.label ILIKE '%albumin%' OR d.label ILIKE '%hetastarch%'
--     OR d.label ILIKE '%pentastarch%' OR d.label ILIKE '%dextran%'
--     OR d.label ILIKE '%packed red blood cell%' OR d.label ILIKE '%red blood cell%'
--     OR d.label ILIKE '%fresh frozen plasma%' OR d.label ILIKE '%plasma %'
--     OR d.label ILIKE '%platelet%' OR d.label ILIKE '%cryoprecipitate%'
--     OR d.label ILIKE '%whole blood%')
-- GROUP BY d.label ORDER BY n DESC;
-- (e) 培养标本类型预览:
-- SELECT spec_type_desc, COUNT(*) AS n
-- FROM mimiciv_hosp.microbiologyevents
-- WHERE charttime >= TIMESTAMP '2180-01-01'  -- 占位, 实际不限时间仅看类型
-- GROUP BY spec_type_desc ORDER BY n DESC LIMIT 30;

CREATE TEMP TABLE cohort AS
SELECT c.stay_id, c.subject_id, c.hadm_id,
       CAST(c.tv AS TIMESTAMP) AS tv,
       CAST(c.t0 AS TIMESTAMP) AS t0,
       CAST(s.suspected_infection_time AS TIMESTAMP) AS soi
FROM read_csv('数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv',
              header = true) AS c
JOIN mimiciv_icu.icustays AS i
  ON i.stay_id = c.stay_id AND i.subject_id = c.subject_id
JOIN mimiciv_derived.sepsis3 AS s
  ON s.stay_id = c.stay_id AND s.subject_id = c.subject_id;

-- 人口学
CREATE TEMP TABLE demo AS
SELECT c.stay_id, a.age, p.gender
FROM cohort AS c
LEFT JOIN mimiciv_derived.age AS a ON a.hadm_id = c.hadm_id
LEFT JOIN mimiciv_hosp.patients AS p ON p.subject_id = c.subject_id;

-- Corrected 2026-10-31: completed evaluation within [tv-24h,tv+1h], nearest tv.
-- Rebuild including negative ICU hours to audit measurement availability.
-- Rolling five-organ scores, partial missing -> 0; all five missing -> NULL.
CREATE TEMP TABLE sofa_rebuilt AS
-- ------------------------------------------------------------------
-- Title: Sequential Organ Failure Assessment (SOFA)
-- This query extracts the sequential organ failure assessment
-- (formally: sepsis-related organ failure assessment).
-- This score is a measure of organ failure for patients in the ICU.
-- The score is calculated for **every hour** of the patient's ICU stay.
-- However, as the calculation window is 24 hours, care should be
-- taken when using the score before the end of the first day,
-- as the data window is limited.
-- ------------------------------------------------------------------

-- Reference for SOFA:
--    Jean-Louis Vincent, Rui Moreno, Jukka Takala, Sheila Willatts,
--    Arnaldo De Mendonça, Hajo Bruining, C. K. Reinhart,
--    Peter M Suter, and L. G. Thijs.
--    "The SOFA (Sepsis-related Organ Failure Assessment) score to
--     describe organ dysfunction/failure."
--    Intensive care medicine 22, no. 7 (1996): 707-710.

-- Variables used in SOFA:
--  GCS, MAP, FiO2, Ventilation status (chartevents)
--  Creatinine, Bilirubin, FiO2, PaO2, Platelets (labevents)
--  Dopamine, Dobutamine, Epinephrine, Norepinephrine (inputevents)
--  Urine output (outputevents)

-- use icustay_hourly to get a row for every hour the patient was in the ICU
-- all of our joins to data will use these times
-- to extract data pertinent to only that hour
WITH co AS (
    SELECT ih.stay_id, ie.hadm_id
        , hr
        -- start/endtime can be used to filter to values within this hour
        , ih.endtime-INTERVAL '1 hour' AS starttime
        , ih.endtime
    FROM mimiciv_derived.icustay_hourly ih
    INNER JOIN mimiciv_icu.icustays ie
        ON ih.stay_id = ie.stay_id
    JOIN cohort c ON c.stay_id=ih.stay_id
    WHERE ih.endtime>=c.tv-INTERVAL '49 hours' AND ih.endtime<=c.tv+INTERVAL '24 hours'
)

, pafi AS (
    -- join blood gas to ventilation durations to determine if patient was vent
    SELECT ie.stay_id
        , bg.charttime
        -- because pafi has an interaction between vent/PaO2:FiO2,
        -- we need two columns for the score
        -- it can happen that the lowest unventilated PaO2/FiO2 is 68,
        -- but the lowest ventilated PaO2/FiO2 is 120
        -- in this case, the SOFA score is 3, *not* 4.
        , CASE
            WHEN vd.stay_id IS NULL THEN pao2fio2ratio ELSE null
        END AS pao2fio2ratio_novent
        , CASE
            WHEN vd.stay_id IS NOT NULL THEN pao2fio2ratio ELSE null
        END AS pao2fio2ratio_vent
    FROM mimiciv_icu.icustays ie
    INNER JOIN mimiciv_derived.bg bg
        ON ie.subject_id = bg.subject_id
    LEFT JOIN mimiciv_derived.ventilation vd
        ON ie.stay_id = vd.stay_id
            AND bg.charttime >= vd.starttime
            AND bg.charttime <= vd.endtime
            AND vd.ventilation_status = 'InvasiveVent'
    WHERE specimen = 'ART.' AND ie.stay_id IN (SELECT stay_id FROM cohort)
)

, vs AS (

    SELECT co.stay_id, co.hr
        -- vitals
        , MIN(vs.mbp) AS meanbp_min
    FROM co
    LEFT JOIN mimiciv_derived.vitalsign vs
        ON co.stay_id = vs.stay_id
            AND co.starttime < vs.charttime
            AND co.endtime >= vs.charttime
    GROUP BY co.stay_id, co.hr
)

, gcs AS (
    SELECT co.stay_id, co.hr
        -- gcs
        , MIN(gcs.gcs) AS gcs_min
    FROM co
    LEFT JOIN mimiciv_derived.gcs gcs
        ON co.stay_id = gcs.stay_id
            AND co.starttime < gcs.charttime
            AND co.endtime >= gcs.charttime
    GROUP BY co.stay_id, co.hr
)

, bili AS (
    SELECT co.stay_id, co.hr
        , MAX(enz.bilirubin_total) AS bilirubin_max
    FROM co
    LEFT JOIN mimiciv_derived.enzyme enz
        ON co.hadm_id = enz.hadm_id
            AND co.starttime < enz.charttime
            AND co.endtime >= enz.charttime
    GROUP BY co.stay_id, co.hr
)

, cr AS (
    SELECT co.stay_id, co.hr
        , MAX(chem.creatinine) AS creatinine_max
    FROM co
    LEFT JOIN mimiciv_derived.chemistry chem
        ON co.hadm_id = chem.hadm_id
            AND co.starttime < chem.charttime
            AND co.endtime >= chem.charttime
    GROUP BY co.stay_id, co.hr
)

, plt AS (
    SELECT co.stay_id, co.hr
        , MIN(cbc.platelet) AS platelet_min
    FROM co
    LEFT JOIN mimiciv_derived.complete_blood_count cbc
        ON co.hadm_id = cbc.hadm_id
            AND co.starttime < cbc.charttime
            AND co.endtime >= cbc.charttime
    GROUP BY co.stay_id, co.hr
)

, pf AS (
    SELECT co.stay_id, co.hr
        , MIN(pafi.pao2fio2ratio_novent) AS pao2fio2ratio_novent
        , MIN(pafi.pao2fio2ratio_vent) AS pao2fio2ratio_vent
    FROM co
    -- bring in blood gases that occurred during this hour
    LEFT JOIN pafi
        ON co.stay_id = pafi.stay_id
            AND co.starttime < pafi.charttime
            AND co.endtime >= pafi.charttime
    GROUP BY co.stay_id, co.hr
)

-- sum uo separately to prevent duplicating values
, uo AS (
    SELECT co.stay_id, co.hr
        -- uo
        , MAX(
            CASE WHEN uo.uo_tm_24hr >= 22 AND uo.uo_tm_24hr <= 30
                THEN uo.urineoutput_24hr / uo.uo_tm_24hr * 24
            END) AS uo_24hr
    FROM co
    LEFT JOIN mimiciv_derived.urine_output_rate uo
        ON co.stay_id = uo.stay_id
            AND co.starttime < uo.charttime
            AND co.endtime >= uo.charttime
    GROUP BY co.stay_id, co.hr
)

-- collapse vasopressors into 1 row per hour
-- also ensures only 1 row per chart time
, vaso AS (
    SELECT
        co.stay_id
        , co.hr
        , MAX(epi.vaso_rate) AS rate_epinephrine
        , MAX(nor.vaso_rate) AS rate_norepinephrine
        , MAX(dop.vaso_rate) AS rate_dopamine
        , MAX(dob.vaso_rate) AS rate_dobutamine
    FROM co
    LEFT JOIN mimiciv_derived.epinephrine epi
        ON co.stay_id = epi.stay_id
            AND co.endtime > epi.starttime
            AND co.endtime <= epi.endtime
    LEFT JOIN mimiciv_derived.norepinephrine nor
        ON co.stay_id = nor.stay_id
            AND co.endtime > nor.starttime
            AND co.endtime <= nor.endtime
    LEFT JOIN mimiciv_derived.dopamine dop
        ON co.stay_id = dop.stay_id
            AND co.endtime > dop.starttime
            AND co.endtime <= dop.endtime
    LEFT JOIN mimiciv_derived.dobutamine dob
        ON co.stay_id = dob.stay_id
            AND co.endtime > dob.starttime
            AND co.endtime <= dob.endtime
    WHERE epi.stay_id IS NOT NULL
        OR nor.stay_id IS NOT NULL
        OR dop.stay_id IS NOT NULL
        OR dob.stay_id IS NOT NULL
    GROUP BY co.stay_id, co.hr
)

, scorecomp AS (
    SELECT
        co.stay_id
        , co.hr
        , co.starttime, co.endtime
        , pf.pao2fio2ratio_novent
        , pf.pao2fio2ratio_vent
        , vaso.rate_epinephrine
        , vaso.rate_norepinephrine
        , vaso.rate_dopamine
        , vaso.rate_dobutamine
        , vs.meanbp_min
        , gcs.gcs_min
        -- uo
        , uo.uo_24hr
        -- labs
        , bili.bilirubin_max
        , cr.creatinine_max
        , plt.platelet_min
    FROM co
    LEFT JOIN vs
        ON co.stay_id = vs.stay_id
            AND co.hr = vs.hr
    LEFT JOIN gcs
        ON co.stay_id = gcs.stay_id
            AND co.hr = gcs.hr
    LEFT JOIN bili
        ON co.stay_id = bili.stay_id
            AND co.hr = bili.hr
    LEFT JOIN cr
        ON co.stay_id = cr.stay_id
            AND co.hr = cr.hr
    LEFT JOIN plt
        ON co.stay_id = plt.stay_id
            AND co.hr = plt.hr
    LEFT JOIN pf
        ON co.stay_id = pf.stay_id
            AND co.hr = pf.hr
    LEFT JOIN uo
        ON co.stay_id = uo.stay_id
            AND co.hr = uo.hr
    LEFT JOIN vaso
        ON co.stay_id = vaso.stay_id
            AND co.hr = vaso.hr
)

, scorecalc AS (
    -- Calculate the final score
    -- note that if the underlying data is missing,
    -- the component is null
    -- eventually these are treated as 0 (normal),
    -- but knowing when data is missing is useful for debugging
    SELECT scorecomp.*
        -- Respiration
        , CASE
            WHEN pao2fio2ratio_vent < 100 THEN 4
            WHEN pao2fio2ratio_vent < 200 THEN 3
            WHEN pao2fio2ratio_novent < 300 THEN 2
            WHEN pao2fio2ratio_vent < 300 THEN 2
            WHEN pao2fio2ratio_novent < 400 THEN 1
            WHEN pao2fio2ratio_vent < 400 THEN 1
            WHEN
                COALESCE(
                    pao2fio2ratio_vent, pao2fio2ratio_novent
                ) IS NULL THEN null
            ELSE 0
        END AS respiration

        -- Coagulation
        , CASE
            WHEN platelet_min < 20 THEN 4
            WHEN platelet_min < 50 THEN 3
            WHEN platelet_min < 100 THEN 2
            WHEN platelet_min < 150 THEN 1
            WHEN platelet_min IS NULL THEN null
            ELSE 0
        END AS coagulation

        -- Liver
        , CASE
            -- Bilirubin checks in mg/dL
            WHEN bilirubin_max >= 12.0 THEN 4
            WHEN bilirubin_max >= 6.0 THEN 3
            WHEN bilirubin_max >= 2.0 THEN 2
            WHEN bilirubin_max >= 1.2 THEN 1
            WHEN bilirubin_max IS NULL THEN null
            ELSE 0
        END AS liver

        -- Cardiovascular
        , CASE
            WHEN rate_dopamine > 15
                OR rate_epinephrine > 0.1
                OR rate_norepinephrine > 0.1
                THEN 4
            WHEN rate_dopamine > 5
                OR rate_epinephrine <= 0.1
                OR rate_norepinephrine <= 0.1
                THEN 3
            WHEN rate_dopamine > 0
                OR rate_dobutamine > 0
                THEN 2
            WHEN meanbp_min < 70 THEN 1
            WHEN
                COALESCE(
                    meanbp_min
                    , rate_dopamine
                    , rate_dobutamine
                    , rate_epinephrine
                    , rate_norepinephrine
                ) IS NULL THEN null
            ELSE 0
        END AS cardiovascular

        -- Neurological failure (GCS)
        , CASE
            WHEN (gcs_min >= 13 AND gcs_min <= 14) THEN 1
            WHEN (gcs_min >= 10 AND gcs_min <= 12) THEN 2
            WHEN (gcs_min >= 6 AND gcs_min <= 9) THEN 3
            WHEN gcs_min < 6 THEN 4
            WHEN gcs_min IS NULL THEN null
            ELSE 0
        END AS cns

        -- Renal failure - high creatinine or low urine output
        , CASE
            WHEN (creatinine_max >= 5.0) THEN 4
            WHEN uo_24hr < 200 THEN 4
            WHEN (creatinine_max >= 3.5 AND creatinine_max < 5.0) THEN 3
            WHEN uo_24hr < 500 THEN 3
            WHEN (creatinine_max >= 2.0 AND creatinine_max < 3.5) THEN 2
            WHEN (creatinine_max >= 1.2 AND creatinine_max < 2.0) THEN 1
            WHEN COALESCE(uo_24hr, creatinine_max) IS NULL THEN null
            ELSE 0
        END AS renal
    FROM scorecomp
)

, score_final AS (
    SELECT s.*
        , COUNT(respiration) OVER w AS resp_n24
        , COUNT(coagulation) OVER w AS coag_n24
        , COUNT(liver) OVER w AS liver_n24
        , COUNT(cns) OVER w AS cns_n24
        , COUNT(renal) OVER w AS renal_n24
        -- Combine all the scores to get SOFA
        -- Impute 0 if the score is missing
        -- the window function takes the max over the last 24 hours
        , COALESCE(
            MAX(respiration) OVER w
            , 0) AS respiration_24hours
        , COALESCE(
            MAX(coagulation) OVER w
            , 0) AS coagulation_24hours
        , COALESCE(
            MAX(liver) OVER w
            , 0) AS liver_24hours
        , COALESCE(
            MAX(cardiovascular) OVER w
            , 0) AS cardiovascular_24hours
        , COALESCE(
            MAX(cns) OVER w
            , 0) AS cns_24hours
        , COALESCE(
            MAX(renal) OVER w
            , 0) AS renal_24hours

        -- sum together data for final SOFA
        , COALESCE(
            MAX(respiration) OVER w
            , 0)
        + COALESCE(
            MAX(coagulation) OVER w
            , 0)
        + COALESCE(
            MAX(liver) OVER w
            , 0)
        + COALESCE(
            MAX(cardiovascular) OVER w
            , 0)
        + COALESCE(
            MAX(cns) OVER w
            , 0)
        + COALESCE(
            MAX(renal) OVER w
            , 0)
        AS sofa_24hours
    FROM scorecalc s
    WINDOW w AS
        (
            PARTITION BY stay_id
            ORDER BY hr
            ROWS BETWEEN 23 PRECEDING AND 0 FOLLOWING
        )
)

SELECT *,respiration_24hours+coagulation_24hours+liver_24hours+cns_24hours+renal_24hours AS noncv_official,
 (resp_n24>0)::INTEGER+(coag_n24>0)::INTEGER+(liver_n24>0)::INTEGER+(cns_n24>0)::INTEGER+(renal_n24>0)::INTEGER AS n_organs,
 CASE WHEN resp_n24+coag_n24+liver_n24+cns_n24+renal_n24=0 THEN NULL ELSE respiration_24hours+coagulation_24hours+liver_24hours+cns_24hours+renal_24hours END AS noncv_observed
 FROM score_final;
CREATE TEMP TABLE sofa_win AS
SELECT c.stay_id,
CASE WHEN s.resp_n24>0 THEN s.respiration_24hours END respiration,
CASE WHEN s.coag_n24>0 THEN s.coagulation_24hours END coagulation,
CASE WHEN s.liver_n24>0 THEN s.liver_24hours END liver,
CASE WHEN s.renal_n24>0 THEN s.renal_24hours END renal,
CASE WHEN s.cns_n24>0 THEN s.cns_24hours END cns,
s.noncv_observed sofa_non_cv,
row_number() OVER(PARTITION BY c.stay_id ORDER BY abs(date_diff('second',c.tv,s.endtime)),s.endtime) rn
FROM cohort c JOIN sofa_rebuilt s USING(stay_id)
WHERE s.hr>=0 AND s.endtime BETWEEN c.tv-INTERVAL '24 hours' AND c.tv+INTERVAL '1 hour';

-- 乳酸: 主定义 (SOI±24h 最高) + 敏感性定义 (tv 前 24h 内最接近 tv)
CREATE TEMP TABLE lac_main AS
SELECT c.stay_id, MAX(bg.lactate) AS lactate_max_soi24
FROM cohort AS c
JOIN mimiciv_derived.bg AS bg ON bg.hadm_id = c.hadm_id
WHERE bg.charttime BETWEEN c.soi - INTERVAL '24 hours' AND c.soi + INTERVAL '24 hours'
  AND bg.lactate IS NOT NULL
GROUP BY c.stay_id;

CREATE TEMP TABLE lac_pre AS
SELECT stay_id, lactate AS lactate_pre_tv
FROM (
    SELECT c.stay_id, bg.lactate,
           ROW_NUMBER() OVER (PARTITION BY c.stay_id ORDER BY bg.charttime DESC) AS rn
    FROM cohort AS c
    JOIN mimiciv_derived.bg AS bg ON bg.hadm_id = c.hadm_id
    WHERE bg.charttime BETWEEN c.tv - INTERVAL '24 hours' AND c.tv
      AND bg.lactate IS NOT NULL
) WHERE rn = 1;

-- Charlson
CREATE TEMP TABLE ch AS
SELECT c.stay_id, ch2.charlson_comorbidity_index AS charlson
FROM cohort AS c
LEFT JOIN mimiciv_derived.charlson AS ch2 ON ch2.hadm_id = c.hadm_id;

-- 感染部位: 窗内最早阳性培养的标本类型映射
CREATE TEMP TABLE infec AS
SELECT stay_id,
       CASE WHEN spec_type_desc ILIKE '%sputum%' OR spec_type_desc ILIKE '%tracheal%'
                 OR spec_type_desc ILIKE '%bronch%' OR spec_type_desc ILIKE '%BAL%'
            THEN 'lung'
            WHEN spec_type_desc ILIKE '%urine%' THEN 'urinary'
            WHEN spec_type_desc ILIKE '%blood%' THEN 'bloodstream'
            WHEN spec_type_desc ILIKE '%peritoneal%' OR spec_type_desc ILIKE '%ascit%'
                 OR spec_type_desc ILIKE '%bile%' OR spec_type_desc ILIKE '%abdominal%'
            THEN 'abdominal'
            ELSE 'other' END AS infection_site
FROM (
    SELECT c.stay_id, m.spec_type_desc,
           ROW_NUMBER() OVER (PARTITION BY c.stay_id ORDER BY m.charttime) AS rn
    FROM cohort AS c
    JOIN mimiciv_hosp.microbiologyevents AS m ON m.hadm_id = c.hadm_id
    WHERE m.charttime BETWEEN c.t0 - INTERVAL '24 hours' AND c.t0 + INTERVAL '48 hours'
      AND m.org_name IS NOT NULL
) WHERE rn = 1;

-- 液体平衡: [tv-24h, tv) 入量 - 出量 (ml)
CREATE TEMP TABLE fluid_in AS
SELECT c.stay_id, SUM(ie.amount) AS vol_in_ml
FROM cohort AS c
JOIN mimiciv_icu.inputevents AS ie ON ie.stay_id = c.stay_id
JOIN mimiciv_icu.d_items AS d ON d.itemid = ie.itemid
WHERE d.linksto = 'inputevents'
  AND (d.label ILIKE '%sodium chloride%' OR d.label ILIKE '%nacl%' OR d.label ILIKE '%ringer%'
    OR d.label ILIKE '%plasmalyte%' OR d.label ILIKE '%normosol%'
    OR d.label ILIKE '%albumin%' OR d.label ILIKE '%hetastarch%'
    OR d.label ILIKE '%pentastarch%' OR d.label ILIKE '%dextran%'
    OR d.label ILIKE '%packed red blood cell%' OR d.label ILIKE '%red blood cell%'
    OR d.label ILIKE '%fresh frozen plasma%' OR d.label ILIKE '%platelet%'
    OR d.label ILIKE '%cryoprecipitate%' OR d.label ILIKE '%whole blood%')
  AND ie.amountuom ILIKE '%ml%'
  AND ie.amount IS NOT NULL
  AND ie.starttime >= c.tv - INTERVAL '24 hours' AND ie.starttime < c.tv
GROUP BY c.stay_id;

CREATE TEMP TABLE fluid_out AS
SELECT c.stay_id, SUM(oe.value) AS vol_out_ml
FROM cohort AS c
JOIN mimiciv_icu.outputevents AS oe ON oe.stay_id = c.stay_id
WHERE oe.valueuom ILIKE 'ml' AND oe.value IS NOT NULL
  AND oe.charttime >= c.tv - INTERVAL '24 hours' AND oe.charttime < c.tv
GROUP BY c.stay_id;

COPY (
    SELECT c.stay_id, c.subject_id, c.hadm_id,
           d.age, d.gender,
           sw.respiration AS sofa_resp, sw.coagulation AS sofa_coag,
           sw.liver AS sofa_liver, sw.renal AS sofa_renal, sw.cns AS sofa_cns,
           sw.sofa_non_cv,
           lm.lactate_max_soi24, lp.lactate_pre_tv,
           ch.charlson,
           COALESCE(ic.infection_site, 'unknown') AS infection_site,
           COALESCE(fi.vol_in_ml, 0) - COALESCE(fo.vol_out_ml, 0) AS fluid_balance_ml
    FROM cohort AS c
    LEFT JOIN demo AS d ON d.stay_id = c.stay_id
    LEFT JOIN (SELECT * FROM sofa_win WHERE rn = 1) AS sw ON sw.stay_id = c.stay_id
    LEFT JOIN lac_main AS lm ON lm.stay_id = c.stay_id
    LEFT JOIN lac_pre AS lp ON lp.stay_id = c.stay_id
    LEFT JOIN ch ON ch.stay_id = c.stay_id
    LEFT JOIN infec AS ic ON ic.stay_id = c.stay_id
    LEFT JOIN fluid_in AS fi ON fi.stay_id = c.stay_id
    LEFT JOIN fluid_out AS fo ON fo.stay_id = c.stay_id
    ORDER BY c.stay_id
)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/baseline.csv'
(HEADER, DELIMITER ',');

-- 提取后审计 (单独运行, 结果贴回对话):
-- SELECT COUNT(*) AS n,
--        COUNT(*) FILTER (WHERE sofa_non_cv IS NOT NULL) AS n_sofa,
--        COUNT(*) FILTER (WHERE lactate_max_soi24 IS NOT NULL) AS n_lac,
--        COUNT(*) FILTER (WHERE infection_site != 'unknown') AS n_site_known
-- FROM read_csv('数据和代码/tv_extraction_mimiciv_v1.0_results/baseline.csv', header = true);
