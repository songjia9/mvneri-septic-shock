-- Investigator decision 2026-10-31: missing/unevaluable hypertension records coded 0; original missingness retained.
SET threads=4;
ATTACH '/path/to/physionet-data/MIMIC_IV_3.1/mimic4.db' AS m (READ_ONLY);
ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS e (READ_ONLY);
CREATE TEMP TABLE mc AS SELECT id,hadm_id FROM read_csv_auto('/path/to/VNERi/数据和代码/table_expansion_20261031/private/mimic_core.csv');
CREATE TEMP TABLE ec AS SELECT patientunitstayid AS id FROM read_csv_auto('/path/to/VNERi/数据和代码/model4871_refresh_20261018/eicu/trajectory_eligible.csv');
COPY (
SELECT c.id,CASE WHEN COUNT(d.icd_code)=0 THEN 0 ELSE MAX(CASE WHEN (d.icd_version=9 AND SUBSTR(REPLACE(d.icd_code,'.',''),1,3) BETWEEN '401' AND '405') OR (d.icd_version=10 AND SUBSTR(UPPER(REPLACE(d.icd_code,'.','')),1,3) BETWEEN 'I10' AND 'I15') THEN 1 ELSE 0 END) END AS hypertension,
COUNT(d.icd_code)>0 AS history_assessable,COUNT(d.icd_code)=0 AS hypertension_record_missing
FROM mc c LEFT JOIN m.mimiciv_hosp.diagnoses_icd d USING(hadm_id) GROUP BY c.id
) TO '/path/to/VNERi/数据和代码/eicu_scores_table1_20261031/private/mimic_hypertension.csv' (HEADER);
COPY (
WITH h AS (
 SELECT c.id,COUNT(p.pasthistoryid) AS history_records,
 MAX(CASE WHEN lower(p.pasthistorypath) LIKE '%/hypertension requiring treatment/%' AND lower(trim(p.pasthistoryvalue))='hypertension requiring treatment' THEN 1 ELSE 0 END) AS htn_positive,
 MAX(CASE WHEN p.pasthistorypath LIKE '%/Organ Systems/%' OR p.pasthistoryvalue IN ('Performed','No Health Problems') THEN 1 ELSE 0 END) AS history_assessable
 FROM ec c LEFT JOIN e.pastHistory p ON p.patientunitstayid=c.id GROUP BY c.id
)
SELECT id,CASE WHEN htn_positive=1 THEN 1 ELSE 0 END AS hypertension,
 history_records,history_assessable,history_assessable=0 AS hypertension_record_missing
FROM h
) TO '/path/to/VNERi/数据和代码/eicu_scores_table1_20261031/private/eicu_hypertension.csv' (HEADER);
COPY (
SELECT 'MIMIC-IV' AS cohort,COUNT(*) n,COUNT(hypertension) observed,COUNT(*)-COUNT(hypertension) missing,SUM(hypertension) positive,SUM(hypertension_record_missing::INTEGER) AS missing_record_coded_no FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_scores_table1_20261031/private/mimic_hypertension.csv')
UNION ALL
SELECT 'eICU-CRD',COUNT(*),COUNT(hypertension),COUNT(*)-COUNT(hypertension),SUM(hypertension),SUM(hypertension_record_missing::INTEGER) FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_scores_table1_20261031/private/eicu_hypertension.csv')
) TO '/path/to/VNERi/数据和代码/eicu_scores_table1_20261031/audit/hypertension_summary.csv' (HEADER);
