-- Reproduction of tv_extraction_mimiciv_v1.0.sql on the local DuckDB database.
-- Run from /path/to/VNERi:
-- duckdb -readonly /path/to/physionet-data/MIMIC_IV_3.1/mimic4.db \
--   -f 数据和代码/tv_extraction_mimiciv_v1.0_results/run_tv_extraction_duckdb.sql
--
-- Source definitions:
-- /path/to/author-exports/tv_extraction_mimiciv_v1.0.sql
-- 数据和代码/septic_shock_mimiciv/sql/01_derived_septic_shock.sql
--
-- Compatibility changes:
-- 1. septic_shock is absent in this DuckDB file; calculate it as a TEMP table
--    from the supplied definition, without changing mimic4.db.
-- 2. Local sepsis3 lacks hadm_id; recover it from icustays by stay_id and subject_id.
-- 3. The supplied Q1 shock CTE selected stay_id only but later used subject_id/hadm_id;
--    carry those IDs from the temporary shock table.
-- 4. tv_source is NULL when no qualifying infusion exists, instead of a misleading
--    constant 'infusion'. The analysis_set categories otherwise match Q1.
-- 5. Apply the user-confirmed first ICU per hospital admission (hadm_id) and
--    age >=18 filters after calculating shock. A patient may contribute more
--    than one hospital admission. ROW_NUMBER gives one deterministic ICU stay
--    per admission even if ICU intime values tie.
-- 6. Limit first_infusion to eligible shock stays early; this is equivalent for
--    the filtered final output.
-- 7. ICU d_items has only one norepinephrine label, without formulation detail.
--    NE in tv_drug means the vasoactive drug class, not norepinephrine base.
--    Formulation is audited separately using prescriptions.gsn.

CREATE TEMP TABLE q0_drug_itemid_audit AS
SELECT d.itemid, d.label,
       COUNT(*) AS n_records,
       COUNT(*) FILTER (WHERE ie.rate IS NOT NULL AND ie.rate > 0) AS n_positive_rate
FROM mimiciv_icu.d_items AS d
JOIN mimiciv_icu.inputevents AS ie ON ie.itemid = d.itemid
WHERE d.linksto = 'inputevents'
  AND (
       d.label ILIKE '%norepinephrine%'
    OR d.label ILIKE '%epinephrine%'
    OR d.label ILIKE '%phenylephrine%'
    OR d.label ILIKE '%dopamine%'
    OR d.label ILIKE '%vasopressin%'
    OR d.label ILIKE '%metaraminol%'
    OR d.label ILIKE '%angiotensin%'
  )
GROUP BY d.itemid, d.label;

COPY (SELECT * FROM q0_drug_itemid_audit ORDER BY label, itemid)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/q0_drug_itemid_audit.csv'
(HEADER, DELIMITER ',');

CREATE TEMP TABLE s3 AS
SELECT i.subject_id, i.hadm_id, i.stay_id,
       GREATEST(s.suspected_infection_time, s.sofa_time) AS t0,
       s.suspected_infection_time AS soi_t
FROM mimiciv_derived.sepsis3 AS s
JOIN mimiciv_icu.icustays AS i
  ON i.stay_id = s.stay_id AND i.subject_id = s.subject_id
WHERE s.sepsis3 = TRUE;

CREATE TEMP TABLE shock AS
WITH vaso AS (
    SELECT s.stay_id, MIN(va.starttime) AS first_vaso_t
    FROM s3 AS s
    JOIN mimiciv_derived.vasoactive_agent AS va ON va.stay_id = s.stay_id
    WHERE va.starttime BETWEEN s.soi_t - INTERVAL '24 hours'
                           AND s.soi_t + INTERVAL '24 hours'
      AND COALESCE(va.norepinephrine, 0) + COALESCE(va.epinephrine, 0)
        + COALESCE(va.dopamine, 0) + COALESCE(va.phenylephrine, 0)
        + COALESCE(va.vasopressin, 0) > 0
    GROUP BY s.stay_id
),
lac AS (
    SELECT s.stay_id, MIN(bg.charttime) AS first_lac_t
    FROM s3 AS s
    JOIN mimiciv_derived.bg AS bg ON bg.hadm_id = s.hadm_id
    WHERE bg.charttime BETWEEN s.soi_t - INTERVAL '24 hours'
                           AND s.soi_t + INTERVAL '24 hours'
      AND bg.lactate > 2
    GROUP BY s.stay_id
)
SELECT s.subject_id, s.hadm_id, s.stay_id, s.t0, s.soi_t,
       v.first_vaso_t, l.first_lac_t,
       GREATEST(s.t0, v.first_vaso_t, l.first_lac_t) AS septic_shock_time
FROM s3 AS s
JOIN vaso AS v ON v.stay_id = s.stay_id
JOIN lac AS l ON l.stay_id = s.stay_id;

CREATE TEMP TABLE first_icu AS
SELECT subject_id, hadm_id, stay_id,
       ROW_NUMBER() OVER (
         PARTITION BY hadm_id ORDER BY intime NULLS LAST, stay_id
       ) AS admission_icu_sequence
FROM mimiciv_icu.icustays;

CREATE TEMP TABLE eligible_shock AS
SELECT s.*
FROM shock AS s
JOIN first_icu AS f ON f.stay_id = s.stay_id
JOIN mimiciv_derived.age AS a ON a.hadm_id = s.hadm_id
WHERE f.admission_icu_sequence = 1
  AND a.age >= 18;

COPY (
    SELECT (SELECT COUNT(*) FROM s3) AS n_sepsis3,
           (SELECT COUNT(*) FROM shock) AS n_shock_all_stays,
           (SELECT COUNT(*) FROM shock AS s
              JOIN first_icu AS f ON f.stay_id = s.stay_id
              WHERE f.admission_icu_sequence = 1) AS n_shock_first_icu_per_admission,
           (SELECT COUNT(*) FROM eligible_shock) AS n_shock_first_icu_per_admission_adult
)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_filter_audit.csv'
(HEADER, DELIMITER ',');

CREATE TEMP TABLE drug_map AS
SELECT d.itemid,
       CASE
         WHEN d.label ILIKE '%norepinephrine%'
              THEN CASE WHEN d.label ILIKE '%bitartrate%'
                             OR d.label ILIKE '%tartrate%'
                        THEN 'JNE' ELSE 'NE' END
         WHEN d.label ILIKE '%phenylephrine%' THEN 'PHE'
         WHEN d.label ILIKE '%epinephrine%' THEN 'EPI'
         WHEN d.label ILIKE '%dopamine%' THEN 'DOP'
         WHEN d.label ILIKE '%vasopressin%' THEN 'VASO'
         WHEN d.label ILIKE '%metaraminol%' THEN 'MET'
         WHEN d.label ILIKE '%angiotensin%' THEN 'ANG2'
       END AS drug_group,
       d.label
FROM mimiciv_icu.d_items AS d
WHERE d.linksto = 'inputevents'
  AND (
       d.label ILIKE '%norepinephrine%'
    OR d.label ILIKE '%epinephrine%'
    OR d.label ILIKE '%phenylephrine%'
    OR d.label ILIKE '%dopamine%'
    OR d.label ILIKE '%vasopressin%'
    OR d.label ILIKE '%metaraminol%'
    OR d.label ILIKE '%angiotensin%'
  );

CREATE TEMP TABLE first_infusion AS
SELECT ie.stay_id, dm.drug_group, MIN(ie.starttime) AS first_start
FROM mimiciv_icu.inputevents AS ie
JOIN drug_map AS dm ON dm.itemid = ie.itemid
JOIN eligible_shock AS s ON s.stay_id = ie.stay_id
WHERE ie.starttime IS NOT NULL
  AND ie.rate IS NOT NULL AND ie.rate > 0
GROUP BY ie.stay_id, dm.drug_group;

CREATE TEMP TABLE tv AS
SELECT stay_id, MIN(first_start) AS tv
FROM first_infusion
GROUP BY stay_id;

CREATE TEMP TABLE cohort_tv AS
SELECT s.subject_id,
       s.hadm_id,
       s.stay_id,
       s.t0,
       t.tv,
       (SELECT MIN(fi.drug_group)
        FROM first_infusion AS fi
        WHERE fi.stay_id = t.stay_id AND fi.first_start = t.tv) AS tv_drug,
       CASE WHEN t.tv IS NOT NULL THEN 'infusion' ELSE NULL END AS tv_source,
       ROUND(EXTRACT(EPOCH FROM (t.tv - s.t0)) / 3600.0, 2)
         AS tv_minus_t0_hours,
       CASE
         WHEN t.tv BETWEEN s.t0 - INTERVAL '24 hours'
                       AND s.t0 + INTERVAL '24 hours' THEN 'main'
         WHEN t.tv > s.t0 + INTERVAL '24 hours'
          AND t.tv <= s.t0 + INTERVAL '7 days' THEN 'sensitivity_24h_7d'
         ELSE 'excluded'
       END AS analysis_set
FROM eligible_shock AS s
LEFT JOIN tv AS t ON t.stay_id = s.stay_id;

COPY (SELECT * FROM cohort_tv ORDER BY stay_id)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv'
(HEADER, DELIMITER ',');

CREATE TEMP TABLE tv_ties AS
SELECT t.stay_id, t.tv,
       COUNT(DISTINCT fi.drug_group) AS n_tied_drugs,
       STRING_AGG(fi.drug_group, ',' ORDER BY fi.drug_group) AS tied_drugs
FROM tv AS t
JOIN first_infusion AS fi
  ON fi.stay_id = t.stay_id AND fi.first_start = t.tv
GROUP BY t.stay_id, t.tv
HAVING COUNT(DISTINCT fi.drug_group) > 1;

COPY (SELECT * FROM tv_ties ORDER BY stay_id)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/tv_ties.csv'
(HEADER, DELIMITER ',');

COPY (
    SELECT COUNT(*) AS n_shock,
           COUNT(DISTINCT stay_id) AS n_unique_stays,
           COUNT(*) FILTER (WHERE tv IS NOT NULL) AS n_with_tv,
           COUNT(*) FILTER (WHERE tv IS NULL) AS n_without_tv,
           COUNT(*) FILTER (WHERE analysis_set = 'main') AS n_main,
           COUNT(*) FILTER (WHERE analysis_set = 'sensitivity_24h_7d')
             AS n_sensitivity_24h_7d,
           COUNT(*) FILTER (WHERE analysis_set = 'excluded') AS n_excluded,
           COUNT(*) FILTER (WHERE tv < t0 - INTERVAL '24 hours')
             AS n_too_early,
           COUNT(*) FILTER (WHERE tv > t0 + INTERVAL '7 days')
             AS n_too_late,
           (SELECT COUNT(*) FROM tv_ties) AS n_tied_stays
    FROM cohort_tv
)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/tv_summary.csv'
(HEADER, DELIMITER ',');

COPY (
    SELECT tv_drug, COUNT(*) AS n_stays,
           COUNT(*) FILTER (WHERE analysis_set = 'main') AS n_main
    FROM cohort_tv
    GROUP BY tv_drug
    ORDER BY tv_drug
)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/tv_drug_counts.csv'
(HEADER, DELIMITER ',');

CREATE TEMP TABLE q2_ne_jne_dose_audit AS
SELECT 'NE_formulation_unknown' AS drug_group,
       dm.label,
       ie.rateuom,
       COUNT(*) AS n_records,
       COUNT(DISTINCT ie.stay_id) AS n_stays,
       ROUND(QUANTILE_CONT(ie.rate, 0.01), 4) AS p1,
       ROUND(QUANTILE_CONT(ie.rate, 0.50), 4) AS p50,
       ROUND(QUANTILE_CONT(ie.rate, 0.99), 4) AS p99
FROM mimiciv_icu.inputevents AS ie
JOIN drug_map AS dm ON dm.itemid = ie.itemid
WHERE dm.label ILIKE '%norepinephrine%'
  AND ie.rate IS NOT NULL AND ie.rate > 0
GROUP BY drug_group, dm.label, ie.rateuom;

COPY (SELECT * FROM q2_ne_jne_dose_audit
      ORDER BY drug_group, label, rateuom)
TO '数据和代码/tv_extraction_mimiciv_v1.0_results/q2_ne_jne_dose_audit.csv'
(HEADER, DELIMITER ',');

